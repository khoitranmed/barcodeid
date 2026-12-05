"""v1.0-rc9-fix: the shipped source and the public data layer are English-only.

The web app is the international release: every string a user can see, every
public data file, and every comment or print that ships in the bundle must be
English. This scans all `src/**/*.py` (tests excluded) and
`src/data/public_notes.csv` for Vietnamese-diacritic characters, comments
included. `ref_reporting_map.csv` is deliberately NOT scanned: its
`complex_reporting_note` column is the internal curator note, never rendered.
"""
from __future__ import annotations

import re
from pathlib import Path

from golden_cases import REPO_ROOT

#: Vietnamese-specific letters (both cases), written as code points. Plain Latin accents used in
#: author names (C with caron, a with acute) are not in this set and are allowed.
VIETNAMESE = re.compile(
    "[\u0103\u00e2\u0111\u00ea\u00f4\u01a1\u01b0\u1ea1\u1ea3\u1eb1\u1eaf\u1eb3\u1eb5\u1eb7\u1ea7\u1ea5\u1ea9\u1eab\u1ead\u1ebb\u1ebd\u1eb9\u1ec1\u1ebf\u1ec3\u1ec5\u1ec7\u1ec9\u0129\u1ecb\u1ecf\u00f5\u1ecd\u1ed3\u1ed1\u1ed5\u1ed7\u1ed9\u1edd\u1edb\u1edf\u1ee1\u1ee3\u1ee7\u0169\u1ee5\u1eeb\u1ee9\u1eed\u1eef\u1ef1\u1ef3\u1ef7\u1ef9\u1ef5"
    "\u0102\u00c2\u0110\u00ca\u00d4\u01a0\u01af\u1ea0\u1ea2\u1eb0\u1eae\u1eb2\u1eb4\u1eb6\u1ea6\u1ea4\u1ea8\u1eaa\u1eac\u1eba\u1ebc\u1eb8\u1ec0\u1ebe\u1ec2\u1ec4\u1ec6\u1ec8\u0128\u1eca\u1ece\u00d5\u1ecc\u1ed2\u1ed0\u1ed4\u1ed6\u1ed8\u1edc\u1eda\u1ede\u1ee0\u1ee2\u1ee6\u0168\u1ee4\u1eea\u1ee8\u1eec\u1eee\u1ef0\u1ef2\u1ef6\u1ef8\u1ef4]")

#: `barcodeid.py` is the v1 LEGACY engine: never imported by app.py, excluded from
#: the web bundle (make_web_bundle.LEGACY_NOT_BUNDLED), so its comments are not
#: part of the shipped surface this test guards.
EXCLUDE = {"barcodeid.py"}
SCAN = [p for p in REPO_ROOT.rglob("*.py") if not {"tests", "tests_provenance"} & set(p.relative_to(REPO_ROOT).parts)
        and ".venv" not in p.parts and "dist" not in p.parts and p.name not in EXCLUDE]
SCAN.append(REPO_ROOT / "data" / "public_notes.csv")


def _hits(path: Path):
    out = []
    for i, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if VIETNAMESE.search(line):
            out.append(f"{path.relative_to(REPO_ROOT)}:{i}: {line.strip()[:100]}")
    return out


def test_shipped_source_and_public_notes_are_english_only():
    assert SCAN, "nothing scanned"
    hits = [h for p in SCAN if p.exists() for h in _hits(p)]
    assert not hits, "Vietnamese text in shipped source / public data:\n  " + "\n  ".join(hits)
