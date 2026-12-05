"""Small guards for specific fixed bugs, each cheap to check and easy to regress.

`test_app_uses_width_api_not_use_container_width` is referenced by name from
requirements.txt, which pins a streamlit release no older than 1.49 partly *because* of it.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
APP_PY = REPO_ROOT / "app.py"


def test_app_uses_width_api_not_use_container_width() -> None:
    """app.py must use width="stretch", not the deprecated use_container_width.

    This is why the streamlit pin in requirements.txt may not go below 1.49: releases below
    that type width= as int and crash on the string, while use_container_width
    warns on every render. Reverting either half breaks the other, so pin both.
    """
    src = APP_PY.read_text(encoding="utf-8")
    offenders = [i + 1 for i, ln in enumerate(src.splitlines())
                 if "use_container_width" in ln]
    assert offenders == [], (
        f"app.py:{offenders} uses the deprecated use_container_width; "
        'use width="stretch" instead')


def test_requirements_pin_streamlit_at_or_above_1_49() -> None:
    """The pinned release and the width= API are one decision; keep them together.

    1.49.0 is the first release where st.dataframe/st.data_editor take
    width="stretch"; up to and including 1.48.1 width is `int | None` and the
    string reaches `proto.width = width`, raising
    TypeError: 'str' object cannot be interpreted as an integer.
    (st.button got width= one release earlier, in 1.48.0, so 1.49 covers all
    three call sites.) The floor was 1.43, which admitted 1.43-1.48.1 and
    crashed on them.
    """
    req = (REPO_ROOT / "requirements.txt").read_text(encoding="utf-8")
    m = re.search(r"^streamlit==(\d+)\.(\d+)", req, re.M)
    assert m, "streamlit pin (==) missing from requirements.txt"
    major, minor = int(m.group(1)), int(m.group(2))
    assert (major, minor) >= (1, 49), (
        f"streamlit pin {major}.{minor} is below 1.49; width='stretch' will crash")


def test_absolute_genus_max_does_not_undercut_calibrated_tau_out(engine) -> None:
    """ABSOLUTE_GENUS_MAX is a backstop, not the primary gate.

    It was once 0.10, below the calibrated tau_out cap of 0.12, which made the
    calibrated (0.10, 0.12] zone unreachable — silently overriding calibration.
    """
    import os
    tau_cap = float(os.getenv("ITS_TAU_OUT_CAP", "0.12"))
    assert engine.ABSOLUTE_GENUS_MAX >= tau_cap, (
        f"ABSOLUTE_GENUS_MAX={engine.ABSOLUTE_GENUS_MAX} silently undercuts the "
        f"calibrated tau_out cap {tau_cap}")


def test_k2p_saturation_ceiling_is_finite(engine) -> None:
    """An infinite K2P made run_query drop the pair, turning an honest
    'very distant' into an error."""
    import math
    assert math.isfinite(engine.K2P_SATURATION_CEILING)
    assert engine.K2P_SATURATION_CEILING > 0


def test_fasta_sniff_requires_a_leading_header(engine) -> None:
    """A '>' appearing mid-line in a table must not trigger FASTA parsing."""
    assert engine._is_fasta_text(">seq1\nACGT")
    assert engine._is_fasta_text("\n  >seq1\nACGT")
    assert not engine._is_fasta_text("sample\tACGT>notaheader")
    assert not engine._is_fasta_text("a,b>c")


def test_quantile_interpolates_between_neighbours(engine) -> None:
    """quantile_from_sorted must interpolate, not floor to the lower neighbour."""
    vals = [0.0, 1.0]
    assert engine.quantile_from_sorted(vals, 0.5) == pytest.approx(0.5)
    assert engine.quantile_from_sorted([5.0], 0.9) == pytest.approx(5.0)
    assert engine.quantile_from_sorted([], 0.5) != engine.quantile_from_sorted([], 0.5)  # nan


def test_bom_prefixed_fasta_is_still_recognised() -> None:
    """FASTA exported from Excel/Notepad carries a UTF-8 BOM; it would otherwise
    fuse onto the first '>' and parse to silently zero records."""
    import sys
    sys.path.insert(0, str(REPO_ROOT))
    import db_maintenance

    assert db_maintenance.looks_like_fasta("﻿>seq1\nACGT")
    assert db_maintenance.strip_bom_bytes(b"\xef\xbb\xbf>seq1") == b">seq1"
    # A BOM and non-BOM copy of one file must hash to the same db_id.
    assert (db_maintenance.strip_bom_bytes(b"\xef\xbb\xbf>s\nACGT")
            == db_maintenance.strip_bom_bytes(b">s\nACGT"))
