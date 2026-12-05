"""B2-B6 (D72-8, Q8/Q9): security settings of the local run package.

The app listens on 127.0.0.1 when run locally (the container overrides the address inside, the host still publishes
127.0.0.1:8501 only); the browser sees exception types, not tracebacks; no font or other asset is fetched from the
network; the uploaded query file name is escaped; a database bundle import is bounded in size and k; the base image is
pinned by digest and the dependencies are installed from a hashed lock; BARCODEID_PUBLIC is off unless set."""
from __future__ import annotations

import io
import re
import tomllib
import zipfile

import pytest

import db_bundle
from golden_cases import REPO_ROOT

CONFIG = tomllib.loads((REPO_ROOT / ".streamlit" / "config.toml").read_text(encoding="utf-8"))
DOCKERFILE = (REPO_ROOT / "Dockerfile").read_text(encoding="utf-8")
COMPOSE = (REPO_ROOT / "docker-compose.yml").read_text(encoding="utf-8")
APP = (REPO_ROOT / "app.py").read_text(encoding="utf-8")


def test_streamlit_listens_on_localhost_and_hides_tracebacks():
    assert CONFIG["server"]["address"] == "127.0.0.1"
    assert CONFIG["server"]["enableXsrfProtection"] is True
    assert CONFIG["server"]["maxUploadSize"] == 50
    assert CONFIG["browser"]["gatherUsageStats"] is False
    assert CONFIG["client"]["showErrorDetails"] == "type"


def test_container_overrides_the_address_and_the_host_publishes_localhost_only():
    assert "--server.address=0.0.0.0" in DOCKERFILE
    assert '"127.0.0.1:8501:8501"' in COMPOSE


def test_base_image_is_pinned_by_digest_and_dependencies_by_hash():
    assert re.search(r"^FROM python:3\.11-slim@sha256:[0-9a-f]{64}$", DOCKERFILE, re.M)
    assert "--require-hashes -r requirements.lock" in DOCKERFILE
    for name in ("requirements.lock", "requirements-dev.lock"):
        lock = (REPO_ROOT / name).read_text(encoding="utf-8")
        pins = re.findall(r"^([A-Za-z0-9_.-]+)==", lock, re.M)
        assert pins and lock.count("--hash=sha256:") >= len(pins), name


def test_public_mode_is_off_unless_set():
    assert "BARCODEID_PUBLIC" not in COMPOSE
    assert "BARCODEID_PUBLIC" not in (REPO_ROOT / "run_app.sh").read_text(encoding="utf-8")
    assert "BARCODEID_PUBLIC" not in (REPO_ROOT / "run_app.bat").read_text(encoding="utf-8")


def test_no_network_asset_in_the_app():
    assert not re.search(r"https?://fonts\.(googleapis|gstatic)\.com|@import\s+url\(\s*['\"]?https?:", APP)


def test_uploaded_query_file_name_is_escaped():
    assert "{html.escape(uploaded.name)}" in APP and "{uploaded.name}" not in APP


def _bundle(k=11, ref_size=10, extra=None) -> bytes:
    manifest = {"k": k, "display_name": "x"}
    return db_bundle.pack_bundle(manifest, b">a|B_c|s\n" + b"A" * ref_size, b"accession,binomial\n", b"{}")


@pytest.mark.parametrize("k", [5, 16, "11", 11.0, None])
def test_bundle_k_must_be_an_integer_from_6_to_15(k):
    with pytest.raises(ValueError, match="k must be an integer 6"):
        db_bundle.read_bundle(_bundle(k=k))


def test_bundle_member_caps_follow_the_shipped_database_size():
    assert db_bundle._MAX == {"ref.fasta": 20 * 1024 * 1024, "reporting_map.csv": 6 * 1024 * 1024,
                              "thresholds.json": 12 * 1024 * 1024, "manifest.json": 64 * 1024}
    with pytest.raises(ValueError, match="too large"):
        db_bundle.read_bundle(_bundle(ref_size=20 * 1024 * 1024 + 1))
    assert db_bundle.read_bundle(_bundle())["manifest"]["k"] == 11


def test_bundle_import_checks_the_owner_quota_before_installing():
    block = APP[APP.index('st.button("Import database"'):APP.index("db_bundle.install_bundle(")]
    assert "OWNER_QUOTA_MB" in block and "_owner_usage_bytes" in block
