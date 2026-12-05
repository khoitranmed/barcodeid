"""D65-2 (signed 2026-10-05): make_web_bundle.py ships what the manifest declares, release from the engine.

Before: a hard-coded 5-key list (no reporting_names) -> the zip lacked data/ref_reporting_names.csv while its
manifest declared it, so the app refused the bundled database; RELEASE / engine freeze were rc9 literals. Now the
data file list is every entry of data/ref_manifest.json, and RELEASE comes from barcodeid next to VERSION. The
extracted bundle must load as the app loads it (verify_database + load_verified_resources) and run `identify`
without --no-verify and without a manifest warning."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import zipfile

import pytest

from golden_cases import REPO_ROOT

import make_web_bundle as mwb  # noqa: E402  (golden_cases puts src/ on sys.path)

DATA = REPO_ROOT / "data"


def _manifest():
    return json.loads((DATA / "ref_manifest.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def bundle(tmp_path_factory):
    from bundle_fixture import build, make_bundle_repo
    from barcodeid import RELEASE
    root = tmp_path_factory.mktemp("bundle")
    out = root / "b.zip"
    proc = build(make_bundle_repo(root, tag=RELEASE), out)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    return out


def test_bundle_ships_every_file_the_manifest_declares(bundle):
    declared = {f"data/{v['path']}" for v in _manifest().values() if isinstance(v, dict) and "path" in v}
    assert "data/ref_reporting_names.csv" in declared
    with zipfile.ZipFile(bundle) as zf:
        names = set(zf.namelist())
        info = json.loads(zf.read("BUNDLE_INFO.json"))
    missing = declared - names
    assert not missing, missing
    assert {"data/ref_manifest.json", "data/public_notes.csv"} <= names
    assert not [n for n in names if n.startswith("data/") and n not in declared
                and n not in ("data/ref_manifest.json", "data/public_notes.csv")]
    keys = {k for k, v in _manifest().items() if isinstance(v, dict) and "path" in v}
    assert keys <= set(info["data_files_sha256"])


def test_release_and_engine_come_from_barcodeid(bundle):
    from barcodeid import RELEASE, VERSION
    with zipfile.ZipFile(bundle) as zf:
        info = json.loads(zf.read("BUNDLE_INFO.json"))
    assert info["engine_version"] == VERSION and info["release"] == RELEASE
    assert mwb.default_bundle_name() == f"barcodeid-web-v{VERSION}.zip"   # RELEASE v1.0: no rc suffix
    assert info["db_counts"] == {"records": 3330, "species": 739, "genera": 213, "type_material": 856}


_LOAD = r"""
import json, os, sys, warnings
sys.path.insert(0, os.getcwd())
warnings.simplefilter("always")
import app
from barcodeid import io_fasta
d = "data"
m = json.load(open(os.path.join(d, "ref_manifest.json"), encoding="utf-8"))
files = {k: os.path.join(d, v["path"]) for k, v in m.items() if isinstance(v, dict)}
print("VERIFY", io_fasta.verify_manifest(m, files))
paths = (os.path.join(d, "ref_k11_index.barcodeid.npz"), os.path.join(d, "ref_thresholds.json"),
         os.path.join(d, "ref_reporting_map.csv"))
app.verify_database(*paths)
app.load_verified_resources(*paths)
print("NAMES", app.reporting_names_for(paths[2]) is not None)
print("LOADED")
"""


def test_extracted_bundle_loads_like_the_app(bundle, tmp_path):
    pytest.importorskip("streamlit")
    root = tmp_path / "web"
    with zipfile.ZipFile(bundle) as zf:
        zf.extractall(root)
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)
    env.pop("PYTHONPATH", None)
    r = subprocess.run([sys.executable, "-c", _LOAD], cwd=str(root), capture_output=True, text=True,
                       encoding="utf-8", env=env)
    assert r.returncode == 0, r.stderr[-3000:]
    assert "VERIFY []" in r.stdout and "NAMES True" in r.stdout and "LOADED" in r.stdout, r.stdout

    seq = []
    take = False
    for line in (root / "data" / "ref.fasta").read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            take = line[1:].startswith("NR_111348.1|")
        elif take:
            seq.append(line.strip())
    (root / "q.fasta").write_text(">q\n" + "".join(seq) + "\n", encoding="utf-8")
    r = subprocess.run([sys.executable, "barcodeid_engine.py", "identify", "q.fasta", "--output-dir", "res"],
                       cwd=str(root), capture_output=True, text=True, encoding="utf-8", env=env)
    out = r.stdout + r.stderr
    assert r.returncode == 0, out[-3000:]
    assert "WARNING" not in out.upper().replace("WARNINGS", ""), out[-3000:]
    assert "--no-verify" not in out
