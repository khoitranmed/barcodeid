#!/usr/bin/env python3
"""Package the BarcodeID Streamlit app + engine + the shipped reference DB into a self-contained, local-run zip,
deterministically, from git.

    python make_web_bundle.py                       # release build of HEAD (HEAD must carry the tag RELEASE)
    python make_web_bundle.py --ref <tag> --out dist/x.zip
    python make_web_bundle.py --dev                 # any committed ref; name ...-dev+<sha7>.zip

Every file comes from the tree of the commit --ref resolves to (`git show`), never from the working directory, and
the working tree must be clean (no uncommitted change to tracked files). VERSION and RELEASE are read from
src/barcodeid/__init__.py AT THAT COMMIT. A release build refuses a commit that does not carry the tag RELEASE.

What goes in (INCLUDE_FILES / INCLUDE_DIRS / the manifest):
  - app.py, barcodeid_engine.py (the shim app.py imports), db_registry.py / db_bundle.py / db_maintenance.py /
    db_results.py, requirements.txt + requirements.lock, run_app.sh / run_app.bat, .streamlit/config.toml
  - barcodeid/ (the engine package; tracked files only)
  - data/: every file data/ref_manifest.json declares (sha256-checked against the manifest at the commit) plus the
    manifest itself, plus public_notes.csv (presentation layer, outside the manifest chain; sha in BUNDLE_INFO)
  - BUNDLE_INFO.json: engine_version, release, decision_rule, git_commit, git_tag (release builds) or null (dev),
    commit_date, data_files_sha256, db_counts (computed from the bundled map)

Deterministic zip: entries sorted by name, no directory entries, every entry dated with the commit time (UTC),
Unix modes taken from the git tree, DEFLATE level 9; BUNDLE_INFO.json is sorted-key JSON. Two builds of one commit
are byte-identical.

Not bundled: barcodeid.py (v1 legacy engine), index/ and models/ (pre-manifest layout), result/ / workspace/ / temp/
(runtime state), tests/, Dockerfile and docker-compose.yml (the container is built from src/ directly), repo-internal
records and analysis scripts.
"""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import time
import zipfile
from datetime import datetime, timezone

SRC = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(SRC)
sys.path.insert(0, SRC)

INCLUDE_FILES = [
    "app.py",
    "barcodeid_engine.py",
    "db_registry.py",
    "db_bundle.py",
    "db_maintenance.py",
    "db_results.py",
    "requirements.txt",
    "requirements.lock",
    "run_app.sh",
    "run_app.bat",
]

INCLUDE_DIRS = [
    "barcodeid",       # engine package
    ".streamlit",    # config.toml
]

#: Default decision rule of this engine (ITS_DECISION_RULE unset); rc6 stays selectable by name and reads
#: data/ref_thresholds_quantile.json.
DECISION_RULE = "hybrid"
#: Presentation-layer data shipped next to the manifest chain but NOT part of it: the public note layer read by
#: app.py / the CLI's Complex_Note column.
EXTRA_DATA_FILES = ["public_notes.csv"]

# Explicitly NOT bundled -- listed here (not just in the docstring) so a future contributor grepping for
# "Dockerfile" finds the decision, not just its absence.
DOCKER_FILES = ["Dockerfile", "docker-compose.yml"]
LEGACY_NOT_BUNDLED = ["barcodeid.py", "index", "models", "result", "workspace"]
SRC_PREFIX = "src/"


class BuildRefused(SystemExit):
    pass


def git(repo, *args, binary=False):
    out = subprocess.run(["git", "-c", "core.autocrlf=false", "-C", repo, *args],
                         capture_output=True, check=True).stdout
    return out if binary else out.decode("utf-8")


def manifest_file_keys(manifest):
    """Every manifest entry that names a data file, in manifest order."""
    return [k for k, v in manifest.items() if isinstance(v, dict) and "path" in v]


def _version_release(init_text):
    v = re.search(r'^VERSION\s*=\s*"([^"]+)"', init_text, re.M)
    r = re.search(r'^RELEASE\s*=\s*"([^"]+)"', init_text, re.M)
    if not (v and r):
        raise BuildRefused("[FATAL] VERSION / RELEASE not found in src/barcodeid/__init__.py at the ref")
    return v.group(1), r.group(1)


def default_bundle_name(version=None, release=None, dev_sha=None):
    """barcodeid-web-v<VERSION>[-<rc suffix of RELEASE>].zip (a final release has none); a dev build adds -dev+<sha7>."""
    if version is None or release is None:
        from barcodeid import RELEASE, VERSION
        version, release = version or VERSION, release or RELEASE
    rc_suffix = release.rsplit("-", 1)[1] if "-" in release else ""
    base = f"barcodeid-web-v{version}-{rc_suffix}" if rc_suffix else f"barcodeid-web-v{version}"
    return base + (f"-dev+{dev_sha}" if dev_sha else "") + ".zip"


def count_db_stats(map_bytes):
    """(n_records, n_species, n_genera, n_type) of the bundled reporting map."""
    species, genera, n_type, n_records = set(), set(), 0, 0
    for row in csv.DictReader(io.StringIO(map_bytes.decode("utf-8-sig"))):
        n_records += 1
        species.add(row.get("binomial", ""))
        genera.add(row.get("genus", ""))
        if (row.get("is_type_strain") or "").strip().lower() == "yes":
            n_type += 1
    return n_records, len(species), len(genera), n_type


def collect(repo, commit):
    """{arcname: (git mode, bytes)} of everything the bundle ships, read from the tree of `commit`."""
    tree = {}
    for line in git(repo, "ls-tree", "-r", "-z", commit, "--", SRC_PREFIX.rstrip("/")).split("\0"):
        if line:
            meta, path = line.split("\t", 1)
            mode, kind = meta.split()[:2]
            if kind == "blob":
                tree[path[len(SRC_PREFIX):]] = mode

    def blob(rel):
        if rel not in tree:
            raise BuildRefused(f"[FATAL] expected file missing at the ref: {SRC_PREFIX}{rel}")
        return git(repo, "show", f"{commit}:{SRC_PREFIX}{rel}", binary=True)

    files = {rel: (tree[rel], blob(rel)) for rel in INCLUDE_FILES}
    for d in INCLUDE_DIRS:
        sub = [rel for rel in tree if rel.startswith(d + "/") and "__pycache__" not in rel and not rel.endswith(".pyc")]
        if not sub:
            raise BuildRefused(f"[FATAL] expected directory missing at the ref: {SRC_PREFIX}{d}/")
        files.update({rel: (tree[rel], blob(rel)) for rel in sub})
    manifest_bytes = blob("data/ref_manifest.json")
    manifest = json.loads(manifest_bytes.decode("utf-8"))
    problems = [f"manifest missing entry: {key}" for key in ("ref_fasta", "reporting_map") if key not in manifest]
    for key in manifest_file_keys(manifest):
        rel = "data/" + manifest[key]["path"]
        if rel not in tree:
            problems.append(f"{key}: file missing at the ref ({rel})")
            continue
        data = blob(rel)
        if hashlib.sha256(data).hexdigest() != manifest[key].get("sha256"):
            problems.append(f"{key}: SHA-256 differs from the manifest ({rel})")
        files[rel] = (tree[rel], data)
    if problems:
        raise BuildRefused("[FATAL] data chain does not match ref_manifest.json at the ref:\n  " + "\n  ".join(problems))
    files["data/ref_manifest.json"] = (tree["data/ref_manifest.json"], manifest_bytes)
    for fn in EXTRA_DATA_FILES:
        files["data/" + fn] = (tree.get("data/" + fn, "100644"), blob("data/" + fn))
    return files, manifest


def main(argv=None):
    ap = argparse.ArgumentParser(description="Build the BarcodeID local-run bundle from a git ref.")
    ap.add_argument("--ref", default="HEAD", help="git ref to build (default HEAD)")
    ap.add_argument("--dev", action="store_true", help="allow an untagged ref; name gets -dev+<sha7>")
    ap.add_argument("--out", default=None, help="output zip, or a directory for the default name")
    ap.add_argument("--repo", default=REPO, help=argparse.SUPPRESS)
    args = ap.parse_args(argv)
    repo = os.path.abspath(args.repo)

    if git(repo, "status", "--porcelain", "--untracked-files=no").strip():
        raise BuildRefused("[REFUSED] the working tree has uncommitted changes to tracked files; commit or stash "
                           "them first (the bundle is built from git, a dirty tree would not match its git_commit)")
    commit = git(repo, "rev-parse", "--verify", f"{args.ref}^{{commit}}").strip()
    version, release = _version_release(git(repo, "show", f"{commit}:{SRC_PREFIX}barcodeid/__init__.py"))
    tags = git(repo, "tag", "--points-at", commit).split()
    if not args.dev and release not in tags:
        raise BuildRefused(f"[REFUSED] {commit[:12]} does not carry the tag {release}; tag the release commit, "
                           f"or build with --dev")
    commit_time = int(git(repo, "show", "-s", "--format=%ct", commit).strip())
    files, manifest = collect(repo, commit)

    n_records, n_species, n_genera, n_type = count_db_stats(files["data/" + manifest["reporting_map"]["path"]][1])
    info = {
        "engine_version": version,
        "release": release,
        "decision_rule": DECISION_RULE,
        "git_commit": commit,
        "git_tag": None if args.dev else release,
        "commit_date": datetime.fromtimestamp(commit_time, timezone.utc).isoformat(timespec="seconds"),
        "data_files_sha256": {
            **{key: manifest[key]["sha256"] for key in manifest_file_keys(manifest)},
            "manifest": hashlib.sha256(files["data/ref_manifest.json"][1]).hexdigest(),
            **{os.path.splitext(fn)[0]: hashlib.sha256(files["data/" + fn][1]).hexdigest() for fn in EXTRA_DATA_FILES},
        },
        "db_counts": {"records": n_records, "species": n_species, "genera": n_genera, "type_material": n_type},
    }
    files["BUNDLE_INFO.json"] = ("100644", (json.dumps(info, indent=2, sort_keys=True) + "\n").encode("utf-8"))

    name = default_bundle_name(version, release, commit[:7] if args.dev else None)
    out_path = args.out or os.path.join(SRC, "dist", name)
    if args.out and (os.path.isdir(args.out) or args.out.endswith(("/", "\\")) or not args.out.endswith(".zip")):
        out_path = os.path.join(args.out, name)
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    stamp = time.gmtime(commit_time)[:6]
    with zipfile.ZipFile(out_path, "w") as zf:
        for arc in sorted(files):
            mode, data = files[arc]
            zi = zipfile.ZipInfo(arc, date_time=stamp)
            zi.create_system = 3
            zi.external_attr = (int(mode, 8) & 0xFFFF) << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            zf.writestr(zi, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    sha = hashlib.sha256(open(out_path, "rb").read()).hexdigest()
    print(f"[bundle] {'dev' if args.dev else 'release'} build of {commit[:12]} ({release}) -> {out_path}")
    print(f"[bundle] {len(files)} entries, sha256 {sha}")
    print(f"[bundle] db_counts={info['db_counts']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
