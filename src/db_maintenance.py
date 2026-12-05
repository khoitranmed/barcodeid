"""Workspace maintenance and input guards (§4/§5) — pure, Streamlit-free.

Kept out of app.py deliberately: these carry real logic (GC eligibility, quota
accounting, input sniffing) that must be unit-testable without a Streamlit
runtime. app.py is a thin wrapper that injects its constants.
"""
from __future__ import annotations

import os
import re
import shutil
import time
from pathlib import Path
from typing import Dict, Iterable, List, Optional

# Content-addressed build directories are exactly 12 lowercase hex chars.
DBDIR_RE = re.compile(r"^[0-9a-f]{12}$")


UTF8_BOM_BYTES = b"\xef\xbb\xbf"
UTF8_BOM_TEXT = "﻿"


def strip_bom_bytes(data: bytes) -> bytes:
    """Drop a leading UTF-8 BOM. FASTA exported from Excel/Notepad on Windows
    often carries one, and the engine opens files as plain 'utf-8', so the BOM
    would glue onto the first '>' and the header would never be recognised —
    yielding a silent empty parse. Normalising here fixes the whole pipeline and
    makes BOM/non-BOM copies of one file hash to the same db_id."""
    return data[len(UTF8_BOM_BYTES):] if data.startswith(UTF8_BOM_BYTES) else data


def strip_bom_text(text: str) -> str:
    return (text or "").lstrip(UTF8_BOM_TEXT)


def looks_like_fasta(text: str) -> bool:
    """True if the first non-blank line is a '>' header (a leading BOM is
    tolerated). Cheap sniff that turns binaries/junk into a clear error instead
    of an obscure parser failure. Defense in depth — not a substitute for real
    parsing."""
    for ln in strip_bom_text(text or "").splitlines():
        s = ln.strip()
        if not s:
            continue
        return s.startswith(">")
    return False


def dir_size(path: os.PathLike | str) -> int:
    """Total bytes of a directory tree; unreadable files are skipped."""
    total = 0
    for root, _dirs, fnames in os.walk(str(path)):
        for fn in fnames:
            try:
                total += os.path.getsize(os.path.join(root, fn))
            except OSError:
                pass
    return total


def owner_usage_bytes(workspace: os.PathLike | str, entries: Dict[str, dict],
                      owner: str) -> int:
    """Disk used by `owner`'s registered databases. The protected built-in ships
    with the app and is never charged to a user's quota."""
    ws = Path(workspace)
    total = 0
    for db_id, e in (entries or {}).items():
        if e.get("protected") or e.get("owner") != owner:
            continue
        d = ws / db_id
        if d.is_dir():
            total += dir_size(d)
    return total


def gc_workspace(workspace: os.PathLike | str, keep_ids: Iterable[str],
                 ttl_hours: float, now: Optional[float] = None,
                 dry_run: bool = False) -> List[str]:
    """Remove content-addressed build dirs that are BOTH unreferenced by the
    registry AND older than `ttl_hours`. Returns the names removed.

    Two guards make this safe: a directory still referenced by any registry
    entry is never touched, and a fresh directory (mtime within the TTL) is
    never touched — so a build in progress, which has no registry entry yet,
    cannot be swept out from under the user.
    """
    ws = Path(workspace)
    if not ws.exists():
        return []
    keep = set(keep_ids or ())
    cutoff = (time.time() if now is None else now) - ttl_hours * 3600.0
    removed: List[str] = []
    for d in ws.iterdir():
        try:
            if not d.is_dir() or not DBDIR_RE.match(d.name):
                continue                     # ignore non-managed dirs entirely
            if d.name in keep:
                continue                     # referenced → keep
            if d.stat().st_mtime > cutoff:
                continue                     # fresh (maybe mid-build) → keep
            if not dry_run:
                shutil.rmtree(d, ignore_errors=True)
            removed.append(d.name)
        except OSError:
            continue
    return removed
