"""B2-B7 (D72-8): the web bundle is built deterministically from git.

Files come from the tree at --ref (never from disk); entries are sorted, carry the commit time and fixed modes;
BUNDLE_INFO.json has commit_date instead of a build time. Two builds from two clones at one ref give the same zip
sha. A release build refuses a commit that does not carry the tag RELEASE; any build refuses a dirty tree; --dev
builds an untagged ref under a name with -dev+<sha7>."""
from __future__ import annotations

import hashlib
import json
import subprocess
import time
import zipfile

import pytest

from bundle_fixture import build, git, make_bundle_repo
from barcodeid import RELEASE, VERSION


@pytest.fixture(scope="module")
def tagged(tmp_path_factory):
    return make_bundle_repo(tmp_path_factory.mktemp("b7"), tag=RELEASE)


def _sha(p) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def test_two_clones_at_one_ref_give_the_same_zip(tagged, tmp_path):
    zips = []
    for name in ("c1", "c2"):
        clone = tmp_path / name
        subprocess.run(["git", "clone", "-q", "--no-local", str(tagged), str(clone)], check=True)
        out = tmp_path / f"{name}.zip"
        proc = build(clone, out, "--ref", RELEASE)
        assert proc.returncode == 0, proc.stdout[-1500:] + proc.stderr[-1500:]
        zips.append(out)
        time.sleep(1.1)   # a build time leaking into the zip would now differ
    assert _sha(zips[0]) == _sha(zips[1])


def test_entries_are_sorted_with_commit_time_and_bundle_info_has_no_build_time(tagged, tmp_path):
    out = tmp_path / "r.zip"
    assert build(tagged, out).returncode == 0
    commit_time = time.gmtime(int(git(tagged, "show", "-s", "--format=%ct", "HEAD").strip()))[:6]
    with zipfile.ZipFile(out) as zf:
        infos = zf.infolist()
        info = json.loads(zf.read("BUNDLE_INFO.json"))
    names = [i.filename for i in infos]
    assert names == sorted(names) and not [n for n in names if n.endswith("/")]
    assert {i.date_time for i in infos} == {commit_time}
    assert {i.create_system for i in infos} == {3}
    assert "build_date_utc" not in info and "git_describe" not in info
    assert info["git_commit"] == git(tagged, "rev-parse", "HEAD").strip()
    assert info["git_tag"] == RELEASE and info["release"] == RELEASE and info["engine_version"] == VERSION
    assert info["commit_date"] == "2026-10-07T00:00:00+00:00"


def test_bundle_name_carries_an_rc_suffix_only_for_a_release_candidate():
    import make_web_bundle as mwb
    assert mwb.default_bundle_name("1.0", "v1.0-rc10") == "barcodeid-web-v1.0-rc10.zip"
    assert mwb.default_bundle_name("1.0", "v1.0") == "barcodeid-web-v1.0.zip"
    assert mwb.default_bundle_name("1.0", "v1.0", dev_sha="abc1234") == "barcodeid-web-v1.0-dev+abc1234.zip"


def test_release_build_of_an_untagged_commit_is_refused_and_dev_build_is_named_dev(tmp_path):
    repo = make_bundle_repo(tmp_path, tag=None)
    proc = build(repo, tmp_path / "x.zip")
    assert proc.returncode != 0 and f"does not carry the tag {RELEASE}" in proc.stdout + proc.stderr
    assert not (tmp_path / "x.zip").exists()
    sha7 = git(repo, "rev-parse", "--short=7", "HEAD").strip()
    proc = build(repo, tmp_path / "dev", "--dev")
    assert proc.returncode == 0, proc.stdout[-1500:] + proc.stderr[-1500:]
    made = list((tmp_path / "dev").glob("*.zip"))
    assert [p.name for p in made] == [f"barcodeid-web-v{VERSION}-dev+{sha7}.zip"]   # RELEASE v1.0: no rc suffix
    with zipfile.ZipFile(made[0]) as zf:
        assert json.loads(zf.read("BUNDLE_INFO.json"))["git_tag"] is None


def test_a_dirty_tree_is_refused(tmp_path):
    repo = make_bundle_repo(tmp_path, tag=RELEASE)
    with open(repo / "src" / "app.py", "a", encoding="utf-8") as fh:
        fh.write("# local edit\n")
    for extra in ((), ("--dev",)):
        proc = build(repo, tmp_path / "y.zip", *extra)
        assert proc.returncode != 0 and "uncommitted changes" in proc.stdout + proc.stderr
