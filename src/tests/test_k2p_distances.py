"""Guards the affine-gap aligner and the K2P transform.

The aligner once used a linear gap of -2 (only 2x the mismatch penalty). That
let it scatter many tiny gaps through divergent regions; because K2P uses
pairwise deletion, those substitutions were then discarded and genuinely
distinct ITS species collapsed toward zero distance.

Measured on the shipped TYPE strains of the Candida parapsilosis complex:

    pair             affine (correct)   linear gap=-2 (old bug)
    meta vs ortho    0.0529             0.0021      <- 25x collapse
    meta vs para     0.0731             0.0214
    ortho vs para    0.0305             0.0108

A collapse like that does not raise an error. It makes two different species
look like one, which is precisely the call this tool exists to make.
"""
from __future__ import annotations

import math
from typing import Dict

import pytest

# Distances between the three TYPE strains of the C. parapsilosis complex.
# Floor is set well above the collapsed values the linear gap produced (0.0021)
# and well below the affine values (0.0305+), so the test pins the behaviour
# without being brittle to small aligner tweaks.
_CRYPTIC_FLOOR = 0.02

# Literal sequences (not looked up via find_ref against the shipped DB): the
# Phase 0.1 rebuild (3090-record release DB) does not carry C. metapsilosis
# or C. orthopsilosis at all (0 hits — a real, documented DB gap, see
# decision D15), so this regression guard
# for the aligner/K2P transform would otherwise silently stop running the
# moment the shipped DB changed. Sequences are the exact NR165186/NR130661/
# NR130673 type strains this test was built against (extracted from the
# pre-Phase-0.1 288-record demo DB, commit e9bf0cc:src/data/ref.fasta) —
# frozen here so the guard is independent of what any given DB build ships.
_TYPE_STRAIN_SEQS = {
    "meta": (  # Candida metapsilosis  CBS10907 (T), NR165186
        "AAGGATCATTACAGAAATAGGAGAAGGTTGCTTAACTGCAATCCTTTTCTTTCTACACATGTGTTTTTC"
        "TTTTTTTTGAAAACTTTGCTTTGGTGGGCCCACGGCCTGCCAGAGATTAAACTCAACCAAATTTTTATT"
        "TAATTGTCAACTTGATTAACTAATAGTCAAAACTTTCAACAACGGATCTCTTGGTTCTCGCATCGATGA"
        "AGAACGCAGCGAAATGCGATAAGTAATATGAATTGCAGATATTCGTGAATCATCGAATCTTTGAACGCA"
        "CATTGCGCCCTTTGGTATTCCAAAGGGCATGCCTGTTTGAGCGTCATTTCTCCCTCAAACCTTCGGGTT"
        "TGGTGTTGAGCGATACGCTGGGTTTGCTTGAAAGAAAGGCGGAGTATAAACTAATGGATAGGTTTTTTT"
        "TTCCACTCATTGGTACAAACTCCAAACATTCTTCCAAATTCGACCTCAAATCAGGTAGGACTACCCGCT"
        "GAACTTAA"
    ),
    "ortho": (  # Candida orthopsilosis ATCC96139 (T), NR130661
        "AAGGATCATTACAGAATGAAAGTGCTTAACTGCATTTTTTTACACATGTGTTTTTCTTTTTTTTTGAAA"
        "ACTTTGCTTTGGTGGGCCCATGGCCTGCCAGAGATTAAACTCAACCAAATTTTATTTAAGTCAACTGAT"
        "TAACTAATAGTCAAAACTTTCAACAACGGATCTCTTGGTTCTCGCATCGATGAAGAACGCAGCGAAATG"
        "CGATAAGTAATATGAATTGCAGATATTCGTGAATCATCGAATCTTTGAACGCACATTGCGCCCTTTGGT"
        "ATTCCAAAGGGCATGCCTGTTTGAGCGTCATTTCTCCCTCAAACCTTCGGGTTTGGTGTTGAGCGATAC"
        "GCTGGGTTTGCTTGAAAGAAAGGCGGAGTATAAACTAATGGATAGGTTTTTTCCACTCATTGGTACAAA"
        "CTCCAAAATTCTTCCAAATTCGACCTCAAATCAGGTAGGACTACCCGCTGAACTTAA"
    ),
    "para": (  # Candida parapsilosis  ATCC22019 (T), NR130673
        "AAGGATCATTACAGAATGAAAAGTGCTTAACTGCATTTTTTCTTACACATGTGTTTTTCTTTTTTTGAA"
        "AACTTTGCTTTGGTAGGCCTTCTATATGGGGCCTGCCAGAGATTAAACTCAACCAAATTTTATTTAATG"
        "TCAACCGATTATTTAATAGTCAAAACTTTCAACAACGGATCTCTTGGTTCTCGCATCGATGAAGAACGC"
        "AGCGAAATGCGATAAGTAATATGAATTGCAGATATTCGTGAATCATCGAATCTTTGAACGCACATTGCG"
        "CCCTTTGGTATTCCAAAGGGCATGCCTGTTTGAGCGTCATTTCTCCCTCAAACCCTCGGGTTTGGTGTT"
        "GAGCGATACGCTGGGTTTGCTTGAAAGAAAGGCGGAGTATAAACTAATGGATAGGTTTTTTCCACTCAT"
        "TGGTACAAACTCCAAAACTTCTTCCAAATTCGACCTCAAATCAGGTAGGACTACCCGCTGAACTTAA"
    ),
}


@pytest.fixture(scope="module")
def cryptic() -> Dict[str, str]:
    return dict(_TYPE_STRAIN_SEQS)


def _k2p(engine, a: str, b: str, **kw) -> float:
    _score, xa, yb, _rc = engine.best_oriented_alignment(a, b, **kw)
    return engine.k2p_from_pairwise(xa, yb)


@pytest.mark.parametrize("left,right", [("meta", "ortho"), ("meta", "para"), ("ortho", "para")])
def test_cryptic_complex_species_stay_separated(engine, cryptic, left: str, right: str) -> None:
    """Distinct species in one complex must not collapse to ~0."""
    d = _k2p(engine, cryptic[left], cryptic[right])
    assert d > _CRYPTIC_FLOOR, (
        f"K2P({left}, {right}) = {d:.4f} collapsed below {_CRYPTIC_FLOOR} — "
        "the aligner is scattering gaps again (check gap_open/gap_extend)"
    )


def test_a_cheap_linear_gap_would_be_caught(engine, cryptic) -> None:
    """Proves the guard above has teeth: the old setting must still fail it."""
    d = _k2p(engine, cryptic["meta"], cryptic["ortho"], gap=-2)
    assert d < _CRYPTIC_FLOOR, (
        "the old linear gap=-2 no longer collapses this pair — either the "
        "aligner changed shape or this guard has become vacuous"
    )


def test_gap_penalties_are_affine_and_ordered(engine) -> None:
    """gap_open must dominate mismatch, or the aligner prefers gaps to
    substitutions and K2P stops seeing real divergence."""
    import inspect
    sig = inspect.signature(engine.align_semiglobal_banded)
    mismatch = sig.parameters["mismatch"].default
    gap_open = sig.parameters["gap_open"].default
    gap_extend = sig.parameters["gap_extend"].default
    assert gap_open < gap_extend, "affine gaps require gap_open cheaper-to-extend than to open"
    assert abs(gap_open) > abs(mismatch) * 4, (
        f"gap_open={gap_open} is too cheap next to mismatch={mismatch}; "
        "the aligner will scatter gaps through divergent regions"
    )


def test_identical_sequences_have_zero_distance(engine, cryptic) -> None:
    for name, seq in cryptic.items():
        assert _k2p(engine, seq, seq) == pytest.approx(0.0, abs=1e-9), name


def test_k2p_is_symmetric(engine, cryptic) -> None:
    ab = _k2p(engine, cryptic["meta"], cryptic["ortho"])
    ba = _k2p(engine, cryptic["ortho"], cryptic["meta"])
    assert ab == pytest.approx(ba, abs=1e-6)


def test_saturated_pairs_return_a_finite_ceiling(engine) -> None:
    """The K2P transform diverges to +inf when transition/transversion
    proportions saturate. Returning inf made run_query silently DROP the pair,
    so an out-of-distribution query got an error instead of an honest
    'very distant'. It must clamp instead."""
    xa = "AGAGAGAGAGAGAGAGAGAG"
    yb = "TCTCTCTCTCTCTCTCTCTC"
    d = engine.k2p_from_pairwise(xa, yb)
    assert math.isfinite(d), "saturated pair returned non-finite K2P; it would be dropped"
    assert d == pytest.approx(engine.K2P_SATURATION_CEILING)


def test_all_gap_columns_yield_nan_not_a_crash(engine) -> None:
    """No aligned positions -> nan (caller filters on isfinite), never ZeroDivisionError."""
    assert math.isnan(engine.k2p_from_pairwise("---", "ACG"))
