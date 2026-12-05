"""FASTA / query / JSONL I-O and artifact path resolution.

Pure move from barcodeid_engine.py (BL-5a): no logic changes.
"""

import csv
import gzip
import hashlib
import json
import math
import os
import re
import tempfile
import warnings
from typing import Dict, List, Optional, Tuple

from barcodeid import VERSION
from barcodeid.config import (
    _IUPAC, DECISION_RULE_HYBRID, DECISION_RULE_RC6, decision_rule,
)


def atomic_write_text(path: str, text: str) -> None:
    """Write `text` to `path` via temp-file + os.replace, so a step killed
    mid-write (Ctrl-C, OOM, power loss) leaves either the old file intact or
    nothing at that path -- never a truncated/corrupt artifact silently
    treated as complete by the next pipeline step. Mirrors db_registry.py's
    `_atomic_write` pattern. Same-directory temp file so os.replace stays
    on one filesystem (atomic on POSIX and Windows alike)."""
    d = os.path.dirname(path) or "."
    os.makedirs(d, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=d, suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            try:
                os.remove(tmp)
            except OSError:
                pass


def atomic_write_json(path: str, data, **json_kwargs) -> None:
    """json.dumps then atomic_write_text -- same crash-safety, JSON artifacts."""
    atomic_write_text(path, json.dumps(data, **json_kwargs))

# ═══════════════════════════════════════════════════════════════════════
# [B] FASTA I/O — from v1, kept 100%
# ═══════════════════════════════════════════════════════════════════════

def _open_text_auto(path: str):
    """Open a text file, transparently decompressing gzip. Detection is by
    magic bytes (\\x1f\\x8b), never by extension — a mis-named .fasta that is
    actually gzipped still opens correctly, and a plain-text .gz does too."""
    with open(path, 'rb') as f:
        magic = f.read(2)
    # D23-E15: utf-8-sig, so a BOM never glues itself to the first '>' header
    # (the first record would otherwise be silently lost).
    if magic == b'\x1f\x8b':
        return gzip.open(path, 'rt', encoding='utf-8-sig')
    return open(path, 'r', encoding='utf-8-sig')

def read_fasta(path: str) -> List[Tuple[str, str]]:
    recs=[]; sid=None; chunks=[]
    with _open_text_auto(path) as f:
        for ln in f:
            if ln.startswith('>'):
                if sid is not None:
                    recs.append((sid, re.sub(r"\s+", "", ''.join(chunks)).upper()))
                sid = ln[1:].strip()
                chunks=[]
            else:
                chunks.append(ln.strip())
    if sid is not None:
        recs.append((sid, re.sub(r"\s+", "", ''.join(chunks)).upper()))
    return recs

def looks_like_seq(s: str) -> bool:
    s = (s or "").strip().upper()
    if not s: return False
    if any(ch not in _IUPAC for ch in s): return False
    return len(s) >= 20

def _is_fasta_text(head: str) -> bool:
    """True only if the first non-blank character is '>'. (L2: a '>' appearing
    mid-line in a table must NOT trigger FASTA parsing.)"""
    return head.lstrip()[:1] == '>'

def read_queries_generic(path: str) -> List[Tuple[str,str]]:
    with _open_text_auto(path) as f:
        head = f.read(8192)
    if _is_fasta_text(head):
        return read_fasta(path)
    recs=[]
    with _open_text_auto(path) as f:
        idx=0
        for raw in f:
            line = raw.strip()
            if not line or line.startswith('#'): continue
            m = re.match(r"^\s*([^:=\t, ]+)\s*[:=]\s*([A-Za-z\-\s]+)\s*$", line)
            if m:
                idc = m.group(1).strip()
                seq = re.sub(r"\s+", "", m.group(2)).upper()
                if looks_like_seq(seq): recs.append((idc, seq)); continue
            parts = re.split(r"[\t, ]+", line, maxsplit=1)
            if len(parts)==2 and looks_like_seq(parts[1]):
                recs.append((parts[0], parts[1].upper())); continue
            if looks_like_seq(parts[0]):
                idx+=1; recs.append((f"seq_{idx}", parts[0].upper())); continue
    return recs

def _json_sanitize(obj):
    """Recursively replace non-finite floats (NaN/inf) with None: json.dumps
    would otherwise emit bare `NaN`/`Infinity`, which is not standard JSON and
    breaks strict parsers on the consumer side."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _json_sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_sanitize(v) for v in obj]
    return obj

def write_jsonl(path: str, objs: List[dict]) -> None:
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for o in objs: f.write(json.dumps(o, ensure_ascii=False) + "\n")

def extract_accession(fasta_id: str) -> str:
    # The accession is the first whitespace-delimited token of the first
    # pipe-delimited field, so "ACC123 note|Genus_sp|strain" -> "ACC123"
    # (previously the whole "ACC123 note" survived and failed mapping lookup).
    tok = fasta_id.split('|', 1)[0].strip()
    parts = tok.split()
    return parts[0] if parts else ""

def normalize_sample_id(s: str) -> str:
    s = (s or "").strip()
    s = re.sub(r"\s+", "", s)
    return s

def genus_from_key(key: Optional[str]) -> Optional[str]:
    if not key: return None
    return re.split(r"[ _]+", key)[0]

def quantile_from_sorted(vals_sorted: List[float], q: float) -> float:
    n = len(vals_sorted)
    if n == 0: return float("nan")
    if n == 1: return float(vals_sorted[0])
    pos = max(0.0, min(float(q), 1.0)) * (n - 1)   # L4: linear interpolation
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return float(vals_sorted[lo] * (1.0 - frac) + vals_sorted[hi] * frac)

def get_ref_basename(ref_path: str) -> str:
    return os.path.splitext(os.path.basename(ref_path))[0]

#: Thresholds file next to `<base>.fasta`, per decision rule (config.decision_rule).
#: hybrid (default since v1.0-rc9) reads the `calibrate --method nn` file at the
#: canonical name; rc6 reads the `--method quantile` file under its own name, so
#: the two can sit side by side and neither is ever silently substituted.
THRESHOLDS_SUFFIX_BY_RULE: Dict[str, str] = {
    DECISION_RULE_HYBRID: "_thresholds.json",
    DECISION_RULE_RC6: "_thresholds_quantile.json",
}
#: Manifest entry name for the thresholds file each rule reads (BL-1 chain).
THRESHOLDS_MANIFEST_KEY_BY_RULE: Dict[str, str] = {
    DECISION_RULE_HYBRID: "thresholds",
    DECISION_RULE_RC6: "thresholds_quantile",
}


def thresholds_path_for(ref_fasta: str, rule: Optional[str] = None) -> str:
    """`<dir>/<base>_thresholds[.suffix].json` for the given (default: active) rule."""
    d = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    return os.path.join(d, base + THRESHOLDS_SUFFIX_BY_RULE[rule or decision_rule()])


def resolve_ref_files(ref_fasta: str) -> Dict[str, str]:
    """Auto-resolve associated files from ref.fasta path.

    "thresholds" follows the active decision rule (THRESHOLDS_SUFFIX_BY_RULE);
    "thresholds_manifest_key" names the manifest entry that hashes it.
    """
    d = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    rule = decision_rule()
    
    # Find index file (glob for k*)
    index_candidates = []
    if os.path.isdir(d):
        for fn in os.listdir(d):
            if fn.startswith(base + "_k") and (
                    fn.endswith("_index.pkl.gz")
                    or fn.endswith("_index.barcodeid.npz")):
                index_candidates.append(os.path.join(d, fn))
    # Pick the most recently BUILT index. A lexicographic sort got this wrong:
    # "ref_k9_index..." sorts AFTER "ref_k10_index...", so rebuilding with k=10
    # while a stale k=9 index lingered silently kept loading k=9. Sort by mtime.
    index_candidates.sort(key=os.path.getmtime, reverse=True)
    
    return {
        "ref_fasta": ref_fasta,
        "reporting_map": os.path.join(d, f"{base}_reporting_map.csv"),
        "thresholds": thresholds_path_for(ref_fasta, rule),
        "thresholds_manifest_key": THRESHOLDS_MANIFEST_KEY_BY_RULE[rule],
        "index": index_candidates[0] if index_candidates else os.path.join(d, f"{base}_k9_index.pkl.gz"),
    }

# ═══════════════════════════════════════════════════════════════════════
# BL-1: manifest SHA-256 chain
# ═══════════════════════════════════════════════════════════════════════

def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def _file_entry(path: str) -> Dict:
    st = os.stat(path)
    return {
        "path": os.path.basename(path),
        "sha256": _sha256_file(path),
        "size": st.st_size,
        "mtime": st.st_mtime,
    }

def manifest_path_for(ref_fasta: str) -> str:
    d = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    return os.path.join(d, f"{base}_manifest.json")

#: D48-N1: manifest key of the reporting names table (<base>_reporting_names.csv).
REPORTING_NAMES_MANIFEST_KEY = "reporting_names"
#: Run-level warning when a database declares no names table (user DB, or the
#: shipped DB before S3): Display_Name then shows the plain reference name.
NO_REPORTING_NAMES_WARNING = (
    "no reporting names table declared in the database manifest; "
    "Display_Name shows the plain reference name")


def reporting_names_path_for(ref_fasta: str) -> str:
    d = os.path.dirname(ref_fasta) or "."
    return os.path.join(d, f"{get_ref_basename(ref_fasta)}_reporting_names.csv")


def read_reporting_names(path: str) -> Dict[str, str]:
    """{identity_binomial_mycobank: display_name} from a D45/D26 names table.

    Rows without an identity key (names the DB does not carry) are skipped; the
    first row of a key wins, as in the S1c registry build (display_of)."""
    out: Dict[str, str] = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            key = (row.get("identity_binomial_mycobank") or "").strip()
            name = (row.get("display_name") or "").strip()
            if key and name:
                out.setdefault(key, name)
    return out


class ManifestError(ValueError):
    """A manifest file exists but cannot be read as a JSON object (D48-E10)."""


def read_manifest(ref_fasta: str) -> Optional[Dict]:
    """None means no manifest file exists (legacy/unverified-artifacts path).

    D48-E10, fail-closed: a manifest that exists but fails to parse raises
    ManifestError. It used to be treated as absent, so a corrupted manifest
    silently downgraded identify to the unverified path. A manifest written by
    another engine version is still returned, with a warning (S3 rebuilds every
    artifact with the current engine)."""
    p = manifest_path_for(ref_fasta)
    if not os.path.exists(p):
        return None
    try:
        with open(p, "r", encoding="utf-8") as f:
            manifest = json.load(f)
    except (OSError, ValueError) as e:
        raise ManifestError(f"manifest {p} cannot be parsed: {e}") from e
    if not isinstance(manifest, dict):
        raise ManifestError(f"manifest {p} is not a JSON object")
    ver = manifest.get("engine_version")
    if ver is not None and ver != VERSION:
        warnings.warn(f"manifest {p} was written by engine_version {ver}; this engine "
                      f"is {VERSION}. Artifacts are verified by sha256 as usual; rebuild "
                      f"them with this engine to clear the warning.")
    return manifest

def write_manifest_entries(ref_fasta: str, entries: Dict[str, str]) -> None:
    """Merge {name: file_path} into the manifest, hashing each file NOW.
    Reads the existing manifest first and only touches the given keys, so
    build-index and calibrate — each responsible for a disjoint subset of
    entries — never blindly wipe out what the other command already wrote.

    A3/BL-1 addendum: also stamps a top-level `engine_version` (barcodeid.VERSION
    at write time), overwritten on every call so it always reflects whichever
    engine build last touched this manifest. Not one of the per-artifact
    `name` entries, so it can't collide with "ref_fasta"/"index"/etc."""
    p = manifest_path_for(ref_fasta)
    manifest: Dict = {}
    if os.path.exists(p):
        try:
            with open(p, "r", encoding="utf-8") as f:
                manifest = json.load(f)
        except Exception:
            manifest = {}
    for name, path in entries.items():
        manifest[name] = _file_entry(path)
    manifest["engine_version"] = VERSION
    # D48-E10: temp file + os.replace, so an interrupted write leaves the
    # previous manifest intact instead of a truncated one.
    atomic_write_json(p, manifest, ensure_ascii=False, indent=2)

def verify_manifest(manifest: Dict, files: Dict[str, str]) -> List[str]:
    """Compare current file hashes against manifest entries for {name: path}.
    Returns a list of human-readable problem strings; empty = all verified.

    A manifest written before `engine_version` existed only warns, never
    fails: it predates this field by construction, and a release manifest
    already on disk must keep verifying exactly as it did before this field
    was added (backward compatible, not retroactively enforced)."""
    if "engine_version" not in manifest:
        warnings.warn(
            "manifest has no engine_version field (written by an engine "
            "build before the field existed); skipping engine-version "
            "provenance check for this manifest."
        )
    problems = []
    for name, path in files.items():
        entry = manifest.get(name)
        if entry is None:
            problems.append(f"{name}: no manifest entry for this artifact")
            continue
        if not os.path.exists(path):
            problems.append(f"{name}: file missing ({path})")
            continue
        actual = _sha256_file(path)
        if actual != entry.get("sha256"):
            problems.append(
                f"{name}: hash mismatch ({path}) — file changed since the "
                f"manifest was written")
    return problems
