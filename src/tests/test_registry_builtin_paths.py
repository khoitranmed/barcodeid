"""Covers Registry.ensure_builtin's path refresh.

The bug this pins: `workspace/registry.json` stores absolute paths, and
docker-compose bind-mounts `./workspace` into the container. A registry written
on a Windows host therefore arrives inside a Linux container still pointing at
'C:\\Users\\...'. ensure_builtin used to be create-if-missing, so it saw the
entry already present and left the dead paths alone — the shipped database was
unusable on the VPS.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from db_registry import BUILTIN_ID, Registry  # noqa: E402

_LINUX_PATHS = {"index": "/app/index/kmer_index.pkl.gz",
                "thresholds": "/app/models/thresholds.json",
                "reporting_map": "/app/data/reporting_map.csv"}

_WINDOWS_PATHS = {"index": "C:\\old_host\\barcodeid\\index\\kmer_index.pkl.gz",
                  "thresholds": "C:\\old_host\\barcodeid\\models\\thresholds.json",
                  "reporting_map": "C:\\old_host\\barcodeid\\data\\reporting_map.csv"}


@pytest.fixture
def registry(tmp_path: Path) -> Registry:
    return Registry(tmp_path / "registry.json")


def test_seeds_builtin_when_absent(registry: Registry) -> None:
    registry.ensure_builtin(_LINUX_PATHS)
    entry = registry.get(BUILTIN_ID)
    assert entry is not None
    assert entry["paths"] == _LINUX_PATHS
    assert entry["protected"] is True
    assert entry["owner"] == "builtin"


def test_stale_paths_from_another_host_are_refreshed(registry: Registry) -> None:
    """The docker bind-mount scenario, end to end."""
    registry.ensure_builtin(_WINDOWS_PATHS)          # written on the Windows host
    registry.ensure_builtin(_LINUX_PATHS)            # app starts inside the container
    assert registry.get(BUILTIN_ID)["paths"] == _LINUX_PATHS, (
        "built-in still points at the old host's paths; it would be dead here")


def test_refresh_preserves_a_user_chosen_display_name(registry: Registry) -> None:
    """`rename` permits relabelling the built-in, so the refresh must not stomp
    that choice while fixing the paths."""
    registry.ensure_builtin(_WINDOWS_PATHS)
    ok, name = registry.rename(BUILTIN_ID, "My lab reference", owner="local")
    assert ok, name
    registry.ensure_builtin(_LINUX_PATHS)
    entry = registry.get(BUILTIN_ID)
    assert entry["display_name"] == "My lab reference"
    assert entry["paths"] == _LINUX_PATHS


def test_refresh_restores_protection_if_it_was_lost(registry: Registry) -> None:
    """A hand-edited or corrupted registry must not leave the shipped database
    deletable."""
    registry.ensure_builtin(_LINUX_PATHS)
    raw = json.loads(registry.path.read_text(encoding="utf-8"))
    raw["databases"][BUILTIN_ID]["protected"] = False
    raw["databases"][BUILTIN_ID]["owner"] = "local"
    registry.path.write_text(json.dumps(raw), encoding="utf-8")

    registry.ensure_builtin(_LINUX_PATHS)
    entry = registry.get(BUILTIN_ID)
    assert entry["protected"] is True
    assert entry["owner"] == "builtin"
    ok, msg = registry.delete(BUILTIN_ID, owner="local")
    assert not ok and "cannot be deleted" in msg


@pytest.mark.parametrize("bad_entry", ["i am not a dict", 42, None, []])
def test_malformed_builtin_entry_is_rebuilt_not_crashed_on(
    registry: Registry, bad_entry: object
) -> None:
    """`_load` promises a corrupt registry never crashes the app. A well-formed
    JSON file carrying a badly-shaped entry must honour that promise too —
    ensure_builtin reads fields off this entry, so it has to check the shape
    before trusting it."""
    registry.path.parent.mkdir(parents=True, exist_ok=True)
    registry.path.write_text(
        json.dumps({"version": 1, "databases": {BUILTIN_ID: bad_entry}}), encoding="utf-8")

    registry.ensure_builtin(_LINUX_PATHS)          # must not raise

    entry = registry.get(BUILTIN_ID)
    assert isinstance(entry, dict)
    assert entry["paths"] == _LINUX_PATHS
    assert entry["protected"] is True
    assert entry["display_name"] == "BarcodeID reference (built-in)"


def test_builtin_survives_a_users_databases(registry: Registry) -> None:
    """Refreshing must not disturb neighbouring entries."""
    registry.ensure_builtin(_WINDOWS_PATHS)
    registry.register("abc123def456", owner="local", display_name="Mine",
                      paths={"index": "/w/abc123def456/i"}, k=9, n_seqs=12)
    registry.ensure_builtin(_LINUX_PATHS)
    assert registry.get("abc123def456")["display_name"] == "Mine"
    assert registry.get("abc123def456")["k"] == 9
    assert registry.get(BUILTIN_ID)["paths"] == _LINUX_PATHS


def test_repeated_calls_do_not_rewrite_the_file(registry: Registry) -> None:
    """ensure_builtin runs on every session start; a no-op call must stay a
    no-op rather than churn the file (and its lock) for nothing."""
    registry.ensure_builtin(_LINUX_PATHS)
    before = registry.path.stat().st_mtime_ns
    for _ in range(3):
        registry.ensure_builtin(_LINUX_PATHS)
    assert registry.path.stat().st_mtime_ns == before


def test_builtin_is_listed_first(registry: Registry) -> None:
    registry.ensure_builtin(_LINUX_PATHS)
    registry.register("abc123def456", owner="local", display_name="Mine",
                      paths={"index": "/w/abc123def456/i"})
    listed = registry.list("local")
    assert listed[0][0] == BUILTIN_ID
