"""Test helper: a throw-away git repository holding the files the web bundle is built from, so builder tests need the
git binary but not the history of the repository the tests run in (the exported R tree has no .git)."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from golden_cases import REPO_ROOT

FIXED_DATE = "2026-10-07T00:00:00+00:00"


def git(repo: Path, *args: str) -> str:
    env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="fixture@localhost", GIT_COMMITTER_NAME="t",
               GIT_COMMITTER_EMAIL="fixture@localhost", GIT_AUTHOR_DATE=FIXED_DATE, GIT_COMMITTER_DATE=FIXED_DATE)
    return subprocess.run(["git", "-c", "core.autocrlf=false", "-C", str(repo), *args], capture_output=True,
                          text=True, check=True, env=env).stdout


def make_bundle_repo(root: Path, tag: str | None) -> Path:
    """Copy the bundle inputs of this checkout into <root>/repo/src, commit them, tag the commit if asked."""
    import make_web_bundle as mwb
    repo = root / "repo"
    src = repo / "src"
    manifest = json.loads((REPO_ROOT / "data" / "ref_manifest.json").read_text(encoding="utf-8"))
    names = (list(mwb.INCLUDE_FILES) + ["barcodeid/__init__.py"]
             + [f"data/{v['path']}" for v in manifest.values() if isinstance(v, dict) and "path" in v]
             + ["data/ref_manifest.json"] + [f"data/{n}" for n in mwb.EXTRA_DATA_FILES])
    for d in mwb.INCLUDE_DIRS:
        names += [p.relative_to(REPO_ROOT).as_posix() for p in (REPO_ROOT / d).rglob("*")
                  if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]
    for n in sorted(set(names)):
        dest = src / n
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO_ROOT / n, dest)
    (repo / ".gitattributes").write_text("* -text\n", encoding="utf-8")
    git(repo, "init", "-q", "-b", "main")
    git(repo, "add", ".")
    git(repo, "commit", "-q", "-m", "bundle inputs")
    if tag:
        git(repo, "tag", "-a", tag, "-m", tag)
    return repo


def build(repo: Path, out: Path, *extra: str) -> subprocess.CompletedProcess:
    """Run the builder of THIS checkout against `repo`."""
    return subprocess.run([sys.executable, str(REPO_ROOT / "make_web_bundle.py"), "--repo", str(repo),
                           "--out", str(out), *extra], capture_output=True, text=True, encoding="utf-8")
