"""D65-3 (signed 2026-10-05): the earlier data/reporting_map.csv is gone; --legacy-v1-paths fails closed.

data/reporting_map.csv (sha 8de04707, the earlier reporting map) was no longer byte-identical to
ref_reporting_map.csv yet
shipped in the image, and `identify --legacy-v1-paths` read it unverified next to whatever index sat in
index/. Now the file is removed from the repo and kept out of the image; the legacy flag stops with a named
error when any of its three files is missing, and never runs a map whose sha differs from the reporting_map
entry of the data/ref.fasta manifest (an unreadable manifest also stops)."""
from __future__ import annotations

import fnmatch
import os
import shutil
import subprocess
import sys

from golden_cases import REPO_ROOT

DATA = REPO_ROOT / "data"
LEGACY = ("index/kmer_index.pkl.gz", "models/thresholds.json", "data/reporting_map.csv")


def _identify_legacy(work):
    (work / "q.fasta").write_text(">q1\n" + _query() + "\n", encoding="utf-8")
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)
    return subprocess.run([sys.executable, str(REPO_ROOT / "barcodeid_engine.py"), "identify", "q.fasta",
                           "--legacy-v1-paths", "--output-dir", "res"],
                          cwd=str(work), capture_output=True, text=True, encoding="utf-8", env=env)


def _query():
    seq, take = [], False
    for line in (DATA / "ref.fasta").read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            take = line[1:].startswith("NR_111348.1|")
        elif take:
            seq.append(line.strip())
    return "".join(seq)


def _legacy_layout(work, with_map: bytes | None, with_chain: bool):
    for d in ("index", "models", "data"):
        (work / d).mkdir(parents=True, exist_ok=True)
    shutil.copy(DATA / "ref_k11_index.barcodeid.npz", work / "index" / "kmer_index.pkl.gz")
    shutil.copy(DATA / "ref_thresholds.json", work / "models" / "thresholds.json")
    if with_map is not None:
        (work / "data" / "reporting_map.csv").write_bytes(with_map)
    if with_chain:
        shutil.copy(DATA / "ref.fasta", work / "data" / "ref.fasta")
        shutil.copy(DATA / "ref_manifest.json", work / "data" / "ref_manifest.json")


def test_legacy_paths_stop_with_a_named_error_when_the_map_is_missing(tmp_path):
    _legacy_layout(tmp_path, with_map=None, with_chain=True)
    r = _identify_legacy(tmp_path)
    out = r.stdout + r.stderr
    assert r.returncode == 2, out[-2000:]
    assert "data/reporting_map.csv" in out and "not found" in out and "Traceback" not in out
    assert not (tmp_path / "res" / "q_result.csv").exists()


def test_legacy_map_equal_to_the_manifest_map_still_runs(tmp_path):
    _legacy_layout(tmp_path, with_map=(DATA / "ref_reporting_map.csv").read_bytes(), with_chain=True)
    r = _identify_legacy(tmp_path)
    assert r.returncode == 0, (r.stdout + r.stderr)[-2000:]
    assert (tmp_path / "res" / "q_result.csv").exists()


def test_legacy_paths_with_an_unreadable_manifest_stop(tmp_path):
    _legacy_layout(tmp_path, with_map=(DATA / "ref_reporting_map.csv").read_bytes(), with_chain=True)
    (tmp_path / "data" / "ref_manifest.json").write_text("{not json", encoding="utf-8")
    r = _identify_legacy(tmp_path)
    assert r.returncode == 2, (r.stdout + r.stderr)[-2000:]
    assert not (tmp_path / "res" / "q_result.csv").exists()
