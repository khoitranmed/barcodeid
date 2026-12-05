"""Type-material detection must recognize both the legacy literal "TYPE"
substring convention and the new " (T)" end-of-strain marker used by
ITS_reference_combined_simple.fasta (591 records in the 651-species DB use
" (T)"/"(type_strain)" — see docs/type_marker_spec.md at repo root).

Guards against the silent failure found during the 2026-08-20 contract audit:
`"TYPE" in strain.upper()` never matches `"CBS_682.71 (T)"`, so every type
specimen in the new reference set would get `is_type_strain=""` /
`priority=0` if the converter ran unpatched.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import barcodeid_engine as E  # noqa: E402


@pytest.mark.parametrize(
    "strain,expected",
    [
        # legacy literal-TYPE convention (backward compatible, unchanged)
        ("CBS17266TYPE", False),
        ("cbs17266type", False),
        ("IMI_096244,_RV_20035,_ATCC_28442,_IHEM_4437_(type_strain)", False),
        # new " (T)" end-of-strain marker
        ("CBS_682.71 (T)", True),
        ("ATCC:204363 (T)", True),
        # false-positive guard: "(T)" not at the very end must NOT match
        ("CBS_682.71 (T) extra_trailing_token", False),
        ("(T)_in_the_middle CBS_1", False),
        # plain strain, no marker at all
        ("CBS_932.97", False),
        ("", False),
        # regression (2026-08-21 QC session): converter_a1.py appends
        # " [ITSx_trimmed]" AFTER the " (T)" marker for trimmed type
        # records (docs/converter_A1_spec.md section 3b), which broke the
        # exact-suffix contract above -- 439 type+trimmed records were
        # silently coming out as non-type. Only this EXACT literal marker
        # is stripped before the end check; unrelated trailing text still
        # must not match (next case).
        ("CBS_682.71 (T) [ITSx_trimmed]", True),
        ("CBS_682.71 (T) [ITSx_trimmed] extra", False),
    ],
)
def test_is_type_strain(strain: str, expected: bool) -> None:
    assert E._is_type_strain(strain) is expected
