"""Guards A2 (roadmap 5.1.1): build_metadata's remaining silent-skip branch.

Audit (2026-08-27) of every skip/continue in build_metadata() found:
  - `if not row: continue` (a FASTA record with no matching reporting_map
    row) -- silently dropped the record from identification/reporting with
    no trace. NOT covered by any prior fix; now warns.
  - `if not species_name: continue` -- already warns (pre-existing).
  - sp2cx multi-complex assignment -- already warns (pre-existing, see
    docstring in metadata.py).
The roadmap's original description (metadata.py:58-59, "silent complex-suffix
absorb") no longer matches current code; that specific case was already
fixed by the sp2cx warnings.warn added before this session (git blame shows
it predates 2026-08-27). This test covers the branch that was still silent.
"""
from __future__ import annotations

import pytest


def test_unmatched_accession_warns_and_is_excluded(engine) -> None:
    ref_db = {"ACC1": "ACGT", "ACC_ORPHAN": "ACGT"}
    rows = [
        {"accession": "ACC1", "binomial": "Testus alpha", "genus": "Testus",
         "complex": "", "strain": ""},
        # No row for ACC_ORPHAN.
    ]
    with pytest.warns(UserWarning, match="ACC_ORPHAN"):
        meta = engine.build_metadata(ref_db, rows)
    assert "ACC1" in meta
    assert "ACC_ORPHAN" not in meta


def test_missing_binomial_still_warns(engine) -> None:
    """Pre-existing guard -- pinned here alongside the new one so both
    silent-skip branches in build_metadata are covered by one file."""
    ref_db = {"ACC1": "ACGT"}
    rows = [{"accession": "ACC1", "binomial": "", "genus": "Testus",
             "complex": "", "strain": ""}]
    with pytest.warns(UserWarning, match="no binomial name"):
        meta = engine.build_metadata(ref_db, rows)
    assert meta == {}
