"""Saved runs: job records retrievable by id (BLAST's RID model), Streamlit-free.

A finished Identify run is written to disk under a short id so it can be reopened
or shared by URL instead of re-run — the single most useful affordance BLAST
offers (`?rid=...`). Records are plain JSON: no pickle, so reopening a run can
never execute anything.

Kept out of app.py because the retention/expiry rules carry real logic and must
be unit-testable without a Streamlit runtime.
"""
from __future__ import annotations

import json
import os
import secrets
import time
from pathlib import Path
from typing import Dict, List, Optional

RID_RE_LEN = 12
_FORMAT = "barcodeid-result"
_VERSION = 1


def new_rid() -> str:
    """Unguessable id. Runs are readable by anyone holding the link, so the id
    must not be enumerable — a counter or a timestamp would leak other users'
    runs."""
    return secrets.token_hex(RID_RE_LEN // 2)


def is_rid(value: str) -> bool:
    v = (value or "").strip().lower()
    return len(v) == RID_RE_LEN and all(c in "0123456789abcdef" for c in v)


def _path(results_dir, rid: str) -> Path:
    return Path(results_dir) / f"{rid}.json"


def save_run(results_dir, rid: str, *, job_title: str, database: str,
             preset: str, top_k: int, records: List[dict],
             engine: str = "") -> str:
    """Persist one run. `records` is the results table as row dicts."""
    d = Path(results_dir)
    d.mkdir(parents=True, exist_ok=True)
    payload = {
        "format": _FORMAT, "version": _VERSION, "rid": rid,
        "job_title": (job_title or "").strip()[:120],
        "database": database, "preset": preset, "top_k": int(top_k),
        "engine": engine,
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "created_ts": time.time(),
        "n_sequences": len(records),
        "records": records,
    }
    tmp = d / f".{rid}.tmp"
    tmp.write_text(json.dumps(payload, ensure_ascii=False, default=str), encoding="utf-8")
    os.replace(tmp, _path(d, rid))
    return rid


def load_run(results_dir, rid: str, ttl_hours: Optional[float] = None) -> Optional[dict]:
    """Return a saved run, or None if the id is malformed, missing, unreadable,
    the wrong format, or expired. Never raises — a bad link is a normal event."""
    if not is_rid(rid):
        return None
    p = _path(results_dir, rid)
    if not p.exists():
        return None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None
    if data.get("format") != _FORMAT:
        return None
    if ttl_hours is not None:
        age_h = (time.time() - float(data.get("created_ts") or 0)) / 3600.0
        if age_h > ttl_hours:
            return None
    return data


def gc_results(results_dir, ttl_hours: float, now: Optional[float] = None) -> List[str]:
    """Delete run records older than the TTL. Returns the rids removed."""
    d = Path(results_dir)
    if not d.exists():
        return []
    cutoff = (time.time() if now is None else now) - ttl_hours * 3600.0
    removed: List[str] = []
    for p in d.glob("*.json"):
        try:
            if p.stat().st_mtime > cutoff:
                continue
            rid = p.stem
            p.unlink()
            removed.append(rid)
        except OSError:
            continue
    return removed


def summarize(run: Dict) -> str:
    """One-line label for a run in a history list."""
    title = run.get("job_title") or "Untitled run"
    n = run.get("n_sequences", 0)
    when = (run.get("created_at") or "")[:16].replace("T", " ")
    return f"{title} · {n} seq · {when}"
