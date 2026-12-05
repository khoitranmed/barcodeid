"""Portable database bundles for BarcodeID (feature T2).

A bundle lets a user carry a built database across sessions without an account:
export → download a .zip, later import → reuse without rebuilding the (slow)
calibration.

Security by construction: the bundle contains ONLY non-executable text —
`ref.fasta`, `reporting_map.csv`, `thresholds.json`, `manifest.json`. It never
contains the pickled k-mer index, and import NEVER unpickles anything. On import
the index is **rebuilt from the trusted FASTA** (calibration is not re-run —
`thresholds.json` is safe JSON). This removes the pickle-deserialisation RCE
surface entirely (finding S2).
"""
from __future__ import annotations

import io
import os
import json
import zipfile
from pathlib import Path
from typing import Callable, Dict

from barcodeid.io_fasta import write_manifest_entries

BUNDLE_FORMAT = "barcodeid-db"
BUNDLE_VERSION = 1

_MANIFEST = "manifest.json"
_REF = "ref.fasta"
_MAP = "reporting_map.csv"
_THR = "thresholds.json"

# Uncompressed-size caps (zip-bomb guard): about ten times the shipped database (ref.fasta 1.9 MB,
# reporting map 0.6 MB, thresholds 1.1 MB).
_MAX = {_REF: 20 * 1024 * 1024, _MAP: 6 * 1024 * 1024,
        _THR: 12 * 1024 * 1024, _MANIFEST: 64 * 1024}
#: k-mer sizes a bundle may declare: the range the app's k selector offers.
K_MIN, K_MAX = 6, 15


def pack_bundle(manifest: dict, ref_bytes: bytes, map_bytes: bytes,
                thr_bytes: bytes) -> bytes:
    """Build a .zip bundle (returned as bytes). `manifest` is caller-supplied
    metadata; `format`/`version` are stamped here."""
    man = dict(manifest)
    man["format"] = BUNDLE_FORMAT
    man["version"] = BUNDLE_VERSION
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(_MANIFEST, json.dumps(man, ensure_ascii=False, indent=2))
        zf.writestr(_REF, ref_bytes)
        zf.writestr(_MAP, map_bytes)
        zf.writestr(_THR, thr_bytes)
    return buf.getvalue()


def read_bundle(zip_bytes: bytes) -> Dict[str, object]:
    """Validate and read a bundle. Only the four known member names are ever
    read (any extra member — e.g. a smuggled pickle — is ignored, never
    extracted). Raises ValueError on anything malformed.

    Returns {"manifest": dict, "ref_bytes", "map_bytes", "thr_bytes"}.
    """
    try:
        zf = zipfile.ZipFile(io.BytesIO(zip_bytes))
    except zipfile.BadZipFile as e:
        raise ValueError(f"Not a valid .zip file: {e}")

    names = set(zf.namelist())
    required = {_MANIFEST, _REF, _MAP, _THR}
    missing = required - names
    if missing:
        raise ValueError(f"Not an BarcodeID bundle — missing: {', '.join(sorted(missing))}")

    def _read(name: str) -> bytes:
        info = zf.getinfo(name)               # exact name only → no traversal
        if info.file_size > _MAX[name]:
            raise ValueError(f"{name} too large ({info.file_size} bytes)")
        return zf.read(name)

    man_raw = _read(_MANIFEST)
    try:
        manifest = json.loads(man_raw.decode("utf-8"))
    except Exception as e:
        raise ValueError(f"Bad manifest JSON: {e}")
    if manifest.get("format") != BUNDLE_FORMAT:
        raise ValueError("Not an BarcodeID database bundle (wrong format tag).")
    k = manifest.get("k")
    if type(k) is not int or not K_MIN <= k <= K_MAX:
        raise ValueError(f"k must be an integer {K_MIN}-{K_MAX}; the bundle declares {k!r}")

    return {"manifest": manifest,
            "ref_bytes": _read(_REF),
            "map_bytes": _read(_MAP),
            "thr_bytes": _read(_THR)}


def install_bundle(zip_bytes: bytes, dest_dir: os.PathLike | str,
                   build_index_fn: Callable[[str, int], None]) -> dict:
    """Write the bundle's safe text artifacts into `dest_dir` under fixed
    basenames, then rebuild the index from the trusted FASTA via
    `build_index_fn(ref_path, k)`. No pickle is ever loaded.

    Returns {"manifest", "dir", "ref_fasta", "reporting_map", "thresholds"}.
    """
    b = read_bundle(zip_bytes)
    ddir = Path(dest_dir)
    ddir.mkdir(parents=True, exist_ok=True)
    # Fixed basename "ref" so the engine's resolve_ref_files finds matching
    # {base}_reporting_map.csv / {base}_thresholds.json / {base}_k*_index.
    ref_path = ddir / "ref.fasta"
    map_path = ddir / "ref_reporting_map.csv"
    thr_path = ddir / "ref_thresholds.json"
    ref_path.write_bytes(b["ref_bytes"])          # type: ignore[arg-type]
    map_path.write_bytes(b["map_bytes"])          # type: ignore[arg-type]
    thr_path.write_bytes(b["thr_bytes"])          # type: ignore[arg-type]

    k = b["manifest"]["k"]                        # validated by read_bundle
    build_index_fn(str(ref_path), k)              # rebuild index from trusted FASTA
    # D48-C1: build-index records ref_fasta/index/reporting_map in the DB manifest;
    # the thresholds file came from the zip, so record its sha too. The app and
    # `identify --ref` then verify an imported DB like any other, and a later edit
    # of ref_thresholds.json is caught instead of silently trusted.
    write_manifest_entries(str(ref_path), {"thresholds": str(thr_path)})

    return {"manifest": b["manifest"], "dir": str(ddir),
            "ref_fasta": str(ref_path), "reporting_map": str(map_path),
            "thresholds": str(thr_path)}
