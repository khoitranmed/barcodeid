"""Guards the k-mer document-frequency cap (`DEFAULT_STOPWORD_DF_FRAC`).

Referenced from barcodeid_engine.py's DEFAULT_STOPWORD_DF_FRAC comment block.

The cap was once 0.02 (5 references in 288) and it silently broke retrieval:
fungal ITS is conserved enough that a 9-mer routinely occurs in dozens of
references, so in a densely-sampled clade every k-mer of a sequence cleared the
cap and the sequence vanished from the index. Two shipped TYPE strains could not
retrieve themselves, and survivors retrieved a truncated candidate set that hid
their true near-neighbours — producing confident species calls measured against
an unrelated genus.

That failure is invisible from the outside: the tool returns a call, just the
wrong one. These tests are the tripwire.
"""
from __future__ import annotations

from typing import Dict, List, Tuple



def test_stopword_frac_is_disabled_by_default(engine) -> None:
    """1.0 = keep every k-mer. Any lower value re-introduces the cliff."""
    assert engine.DEFAULT_STOPWORD_DF_FRAC == 1.0


def test_shipped_index_was_built_without_a_cap(kmer_index) -> None:
    """The shipped artifact must match the engine default it was built under."""
    assert kmer_index.stop == 1.0, (
        f"shipped index was built with stopword_df_frac={kmer_index.stop}; "
        "rebuild it (python barcodeid_engine.py build-index data/ref.fasta -k 9)"
    )


def test_every_reference_retrieves_itself(kmer_index, ref_db: Dict[str, str]) -> None:
    """The bundle verification check: every reference retrieves itself.

    A reference that cannot retrieve its own sequence is unreachable by any
    query, no matter how close.
    """
    unretrievable = [sid for sid, seq in ref_db.items()
                     if not kmer_index.query(seq, top_k=50)]
    assert unretrievable == [], (
        f"{len(unretrievable)} reference(s) cannot retrieve themselves: "
        f"{unretrievable[:5]}"
    )


# Depth of the shallowest search preset (`fast`). Every reference must sit well
# inside it when queried with its own sequence, or that preset silently cannot
# find it.
_FAST_PRESET_TOP_K = 20
# Observed worst self-rank across the shipped 288 references was 3 (assert 5).
# Phase 0.1's 3090-record release DB is far more densely sampled per species
# (e.g. Aspergillus section Aspergillus has dozens of near-identical sisters),
# so more legitimate near-ties push self-rank deeper — observed worst is now
# 14 (Aspergillus_montevidensis, OW983683.1), 0 unretrievable at top_k=20.
# Assert 16 (+2 buffer, same margin convention as before) — still 4 short of
# the fast preset's top_k=20 cutoff.
_MAX_SELF_RANK = 16


def test_every_reference_ranks_near_the_top_for_its_own_sequence(
    kmer_index, ref_db: Dict[str, str]
) -> None:
    """Stronger than mere retrievability: the true match must sit high enough
    that even the shallowest preset keeps it.

    Not rank 1: the k-mer index is a candidate *filter*, not the ranker — K2P
    alignment does the ranking. Near-identical sisters legitimately outscore each
    other on shared k-mers (A. oryzae's best k-mer hit is A. aflatoxiformans, and
    the K2P stage still resolves it correctly to the flavus complex). Demanding
    rank 1 would encode a property the design never promised.
    """
    deep: List[Tuple[str, int]] = []
    for sid, seq in ref_db.items():
        ranked = [s for s, _score in kmer_index.query(seq, top_k=_FAST_PRESET_TOP_K)]
        rank = ranked.index(sid) + 1 if sid in ranked else 10 ** 6
        if rank > _MAX_SELF_RANK:
            deep.append((sid, rank))
    assert deep == [], (
        f"references buried below rank {_MAX_SELF_RANK} by their own sequence "
        f"(fast preset keeps only {_FAST_PRESET_TOP_K}): {deep[:5]}")


def test_densely_sampled_clade_stays_retrievable(kmer_index, ref_db: Dict[str, str]) -> None:
    """The specific shape of the old bug: the better-sampled a species was, the
    less findable it became. Candida_metapsilosis (3 records, the densest
    sampling of the parapsilosis complex in the 288-record demo DB) is not in
    the Phase 0.1 3090-record release DB at all (a real, documented gap — see
    decision D15). Histoplasma_capsulatum
    (7 records) is now the single most densely-sampled species in the shipped
    set, so it is the new canary.
    """
    # Not necessarily rank 1: querying with X's own sequence gives X the
    # maximum achievable idf-weighted overlap score, but an (near-)identical
    # sibling can tie it, and ties break on postings/insertion order — the
    # same "filter, not ranker" property test_every_reference_ranks_near_the_
    # top_for_its_own_sequence documents above. What the old k-mer-cap bug
    # broke was retrievability, not rank-1 exactness, so pin to a tight-but-
    # not-exact bound (top 3 of a 7-member clade) rather than the DB-size-
    # dependent literal top1 the original 3-record case happened to get.
    meta_ids = [sid for sid in ref_db if "Histoplasma_capsulatum" in sid]
    assert len(meta_ids) == 7, "reference set changed; update this test's premise"
    for sid in meta_ids:
        ranked = [s for s, _score in kmer_index.query(ref_db[sid], top_k=50)]
        rank = ranked.index(sid) + 1 if sid in ranked else 10 ** 6
        assert rank <= 3, f"{sid} lost to the k-mer cap (self-rank {rank})"


def test_a_restrictive_cap_would_be_caught(engine, ref_records) -> None:
    """Proves the tests above have teeth.

    Rebuilds a small index with the old 0.02 cap and asserts it demonstrably
    breaks retrieval. If this test ever fails, the cap is no longer load-bearing
    and the guards above are testing nothing.
    """
    subset = ref_records[:60]
    crippled = engine.KmerIndex(k=9, stopword_df_frac=0.02)
    crippled.build(subset)
    blind = [sid for sid, seq in subset if not crippled.query(seq, top_k=50)]
    assert blind, (
        "a 0.02 cap no longer breaks retrieval on this reference subset — "
        "the recall guards above may have become vacuous"
    )
