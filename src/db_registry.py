"""Content-addressed registry for BarcodeID reference databases.

Separates an **immutable storage id** (`db_id` = content hash of the reference
FASTA) from a **mutable display label** (`display_name`) the user can rename at
will. Because every artifact path keys off `db_id`, a rename is a one-field
update that can never collide or orphan files, and identical uploads share one
`db_id` (free deduplication → the T1 build cache).

JSON-backed, dependency-free. Writes are atomic (temp file + os.replace) and
guarded by a best-effort lockfile so concurrent Streamlit sessions do not
corrupt the registry.
"""
from __future__ import annotations

import json
import os
import time
import hashlib
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, List, Optional, Tuple

BUILTIN_ID = "builtin-its"


def compute_db_id(fasta_bytes: bytes) -> str:
    """Immutable storage id = first 12 hex of sha256(reference bytes)."""
    return hashlib.sha256(fasta_bytes).hexdigest()[:12]


def sha256_hex(fasta_bytes: bytes) -> str:
    return hashlib.sha256(fasta_bytes).hexdigest()


class Registry:
    def __init__(self, path: os.PathLike | str):
        self.path = Path(path)

    # ── low-level IO ────────────────────────────────────────────────────
    def _load(self) -> dict:
        if not self.path.exists():
            return {"version": 1, "databases": {}}
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
            data.setdefault("databases", {})
            return data
        except Exception:
            # A corrupt registry must not crash the app; start clean but keep a
            # backup so nothing is silently lost.
            try:
                self.path.replace(self.path.with_suffix(".json.corrupt"))
            except Exception:
                pass
            return {"version": 1, "databases": {}}

    def _atomic_write(self, data: dict) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=str(self.path.parent), suffix=".tmp")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2, ensure_ascii=False)
            os.replace(tmp, self.path)
        finally:
            if os.path.exists(tmp):
                try:
                    os.remove(tmp)
                except OSError:
                    pass

    @contextmanager
    def _lock(self, timeout: float = 5.0):
        lock = self.path.with_suffix(".lock")
        lock.parent.mkdir(parents=True, exist_ok=True)
        start = time.time()
        fd = None
        while True:
            try:
                fd = os.open(str(lock), os.O_CREAT | os.O_EXCL | os.O_RDWR)
                break
            except FileExistsError:
                if time.time() - start > timeout:
                    # Stale lock (crashed writer): break it and proceed.
                    try:
                        os.remove(lock)
                    except OSError:
                        pass
                    continue
                time.sleep(0.05)
        try:
            yield
        finally:
            if fd is not None:
                os.close(fd)
            try:
                os.remove(lock)
            except OSError:
                pass

    # ── name uniqueness ─────────────────────────────────────────────────
    @staticmethod
    def _unique_name(dbs: dict, owner: str, name: str, exclude_id: str = "") -> str:
        name = (name or "").strip() or "Untitled database"
        taken = {e["display_name"] for i, e in dbs.items()
                 if i != exclude_id and e.get("owner") == owner}
        if name not in taken:
            return name
        n = 2
        while f"{name} ({n})" in taken:
            n += 1
        return f"{name} ({n})"

    # ── public API ──────────────────────────────────────────────────────
    def ensure_builtin(self, paths: Dict[str, str]) -> None:
        """Seed the protected built-in entry, and keep its paths current.

        Paths are refreshed on every call, not just at creation. The built-in
        database ships *inside* the app directory, so its location is a property
        of where the app is running right now — never of whatever machine last
        wrote registry.json. Those two diverge routinely:

          - docker-compose bind-mounts ./workspace into the container, so a
            registry.json written on a Windows host arrives with paths like
            'C:\\Users\\...\\index\\kmer_index.pkl.gz' that cannot resolve under
            /app, and the built-in database goes dead on the VPS;
          - moving or renaming the app directory breaks it the same way locally.

        Create-if-missing left those stale paths in place forever. Re-stamping
        them is what makes the registry portable. `display_name` is deliberately
        preserved — `rename` lets a user relabel the built-in, and that choice is
        theirs to keep.
        """
        with self._lock():
            data = self._load()
            entry = data["databases"].get(BUILTIN_ID)
            # A malformed entry (hand-edited file, truncated write, a version
            # that stored something else here) is treated as absent and rebuilt.
            # `_load` already guarantees a corrupt registry never crashes the
            # app; that guarantee has to hold for a well-formed file carrying a
            # badly-shaped entry too, or this method reintroduces the crash it
            # is meant to prevent.
            if not isinstance(entry, dict):
                entry = None
            if entry is None:
                data["databases"][BUILTIN_ID] = {
                    "display_name": "BarcodeID reference (built-in)",
                    "owner": "builtin", "protected": True,
                    "paths": dict(paths), "k": None, "n_seqs": None,
                    "checksum": None, "created_at": None,
                }
            elif (entry.get("paths") != dict(paths)
                  or not entry.get("protected")
                  or entry.get("owner") != "builtin"):
                # Re-stamp the fields that define the built-in. Never trust a
                # registry on disk to have kept it protected: without this, a
                # hand-edited or corrupted entry could drop `protected` and make
                # the shipped database deletable.
                entry["paths"] = dict(paths)
                entry["protected"] = True
                entry["owner"] = "builtin"
            else:
                return                      # already correct; skip the write
            self._atomic_write(data)

    def register(self, db_id: str, owner: str, display_name: str,
                 paths: Dict[str, str], k: Optional[int] = None,
                 n_seqs: Optional[int] = None, checksum: Optional[str] = None) -> str:
        """Upsert a built database. Keeps an existing display_name on rebuild;
        assigns a per-owner-unique name on first registration."""
        with self._lock():
            data = self._load()
            dbs = data["databases"]
            existing = dbs.get(db_id)
            if existing:
                existing["paths"] = dict(paths)
                if k is not None:
                    existing["k"] = int(k)
                if n_seqs is not None:
                    existing["n_seqs"] = int(n_seqs)
            else:
                dbs[db_id] = {
                    "display_name": self._unique_name(dbs, owner, display_name),
                    "owner": owner, "protected": False,
                    "paths": dict(paths),
                    "k": (int(k) if k is not None else None),
                    "n_seqs": (int(n_seqs) if n_seqs is not None else None),
                    "checksum": checksum,
                    "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                }
            self._atomic_write(data)
        return db_id

    def rename(self, db_id: str, new_name: str, owner: str) -> Tuple[bool, str]:
        """Rename a DB's label. Returns (ok, message). Only the owner may rename;
        the built-in DB may be relabelled but never deleted/overwritten."""
        with self._lock():
            data = self._load()
            dbs = data["databases"]
            e = dbs.get(db_id)
            if not e:
                return False, "Database not found."
            if e.get("owner") not in (owner, "builtin"):
                return False, "You can only rename your own databases."
            unique = self._unique_name(dbs, e.get("owner"), new_name, exclude_id=db_id)
            e["display_name"] = unique
            self._atomic_write(data)
        return True, unique

    def delete(self, db_id: str, owner: str) -> Tuple[bool, str]:
        with self._lock():
            data = self._load()
            dbs = data["databases"]
            e = dbs.get(db_id)
            if not e:
                return False, "Database not found."
            if e.get("protected"):
                return False, "The built-in database cannot be deleted."
            if e.get("owner") != owner:
                return False, "You can only delete your own databases."
            del dbs[db_id]
            self._atomic_write(data)
        return True, "Deleted."

    def get(self, db_id: str) -> Optional[dict]:
        return self._load()["databases"].get(db_id)

    def all(self) -> Dict[str, dict]:
        """Every registered database, keyed by db_id. Used by workspace GC to
        decide which content-addressed directories are still referenced."""
        return dict(self._load()["databases"])

    def list(self, owner: str) -> List[Tuple[str, dict]]:
        """Built-in first, then this owner's databases (newest first)."""
        dbs = self._load()["databases"]
        out: List[Tuple[str, dict]] = []
        if BUILTIN_ID in dbs:
            out.append((BUILTIN_ID, dbs[BUILTIN_ID]))
        owned = [(i, e) for i, e in dbs.items()
                 if i != BUILTIN_ID and e.get("owner") == owner]
        owned.sort(key=lambda kv: kv[1].get("created_at") or "", reverse=True)
        out.extend(owned)
        return out
