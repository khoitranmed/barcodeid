"""Acceptance tests for review batch B fixes (F1..F11) on barcodeid_engine.py.

Runs the real CLI (build-index / calibrate / identify) as subprocesses on a
tiny synthetic fixture (tests/fixtures/mini_ref.fasta — no real isham_db data)
so pickled KmerIndex objects resolve correctly and behavior is tested at the
same surface users hit.
"""
import csv
import json
import os
import shutil
import subprocess
import sys

import pytest

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_DIR = os.path.dirname(TESTS_DIR)
SCRIPT = os.path.join(SRC_DIR, "barcodeid_engine.py")
FIXTURES = os.path.join(TESTS_DIR, "fixtures")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import barcodeid_engine as m  # noqa: E402


def _run(args, cwd, env_extra=None, check=True):
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    proc = subprocess.run(
        [sys.executable, SCRIPT] + args,
        cwd=cwd, env=env, capture_output=True, text=True,
    )
    if check and proc.returncode != 0:
        raise AssertionError(
            f"CLI failed ({args}): rc={proc.returncode}\n"
            f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
        )
    return proc


@pytest.fixture(scope="session")
def pipeline(tmp_path_factory):
    """Copy fixtures to a temp dir, run build-index → calibrate → identify."""
    work = tmp_path_factory.mktemp("review_b")
    for fn in ("mini_ref.fasta", "mini_ref_reporting_map.csv", "mini_query.fasta"):
        shutil.copy(os.path.join(FIXTURES, fn), work / fn)

    build = _run(["build-index", "mini_ref.fasta", "-k", "9"], cwd=work)
    # F4 pins the quantile LOO ("excluding N unmapped record(s)"); since T1 the
    # CLI default is --method nn, so the rc6 path is requested by name.
    calibrate = _run(["calibrate", "mini_ref.fasta", "--method", "quantile"], cwd=work)
    # T2: `--method quantile` writes mini_ref_thresholds_quantile.json, the file
    # the rc6 rule reads, so this pipeline identifies under rc6 (one line).
    identify = _run(
        ["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
         "--output-dir", "res"],
        cwd=work, env_extra={"ITS_DECISION_RULE": "rc6"},
    )
    return {
        "dir": work,
        "build": build,
        "calibrate": calibrate,
        "identify": identify,
        "result_csv": work / "res" / "mini_query_result.csv",
        "stats_json": work / "res" / "mini_query_stats.json",
        "run_log": work / "res" / "mini_query_run.log",
    }


# ── F1: nearest_is_type must use _is_type_strain() ──────────────────────

@pytest.mark.parametrize("strain,expected", [
    ("CBS17266TYPE", False),
    ("CBS_682.71 (T)", True),
    ("CBS_682.71 (T) [ITSx_trimmed]", True),
    ("strain(T)extra", False),
])
def test_f1_is_type_strain_conventions(strain, expected):
    assert m._is_type_strain(strain) is expected


# ── F2: ABSOLUTE_GENUS_MAX follows ITS_TAU_OUT_CAP ──────────────────────

def _import_abs_genus_max(env_extra):
    env = os.environ.copy()
    env.pop("ITS_TAU_OUT_CAP", None)
    env.update(env_extra or {})
    return subprocess.run(
        [sys.executable, "-c",
         "import barcodeid_engine; print(barcodeid_engine.ABSOLUTE_GENUS_MAX)"],
        cwd=SRC_DIR, env=env, capture_output=True, text=True,
    )


def _abs_genus_max(env_extra):
    out = _import_abs_genus_max(env_extra)
    assert out.returncode == 0, out.stderr
    return float(out.stdout.strip())


def test_f2_absolute_genus_max_default():
    assert _abs_genus_max({}) == 0.12


def test_f2_absolute_genus_max_rejects_env_cap_above_constant():
    out = _import_abs_genus_max({"ITS_TAU_OUT_CAP": "0.15"})
    assert out.returncode != 0
    assert "[CONFIG ERROR]" in out.stderr and "ITS_TAU_OUT_CAP" in out.stderr, out.stderr


def test_f2_absolute_genus_max_never_below_floor():
    assert _abs_genus_max({"ITS_TAU_OUT_CAP": "0.08"}) == 0.12


# ── F3: voucher columns surfaced in identify CSV ────────────────────────

def _read_result_csv(pipeline):
    with open(pipeline["result_csv"], newline="", encoding="utf-8-sig") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def test_f3_csv_has_voucher_columns_and_consistent_width(pipeline):
    header, rows = _read_result_csv(pipeline)
    i = header.index("Nearest_Species")
    assert header[i + 1:i + 4] == [
        "Nearest_Accession", "Nearest_Strain", "Nearest_Is_Type"]
    assert rows, "no data rows"
    for r in rows:
        assert len(r) == len(header), (len(r), len(header), r)


def test_f3_voucher_values_populated_on_success(pipeline):
    header, rows = _read_result_csv(pipeline)
    acc_i = header.index("Nearest_Accession")
    strain_i = header.index("Nearest_Strain")
    type_i = header.index("Nearest_Is_Type")
    id_i = header.index("Primary_ID")
    success = [r for r in rows if r[id_i] != "ERROR"]
    errors = [r for r in rows if r[id_i] == "ERROR"]
    assert success and errors  # fixture has both kinds
    for r in success:
        assert r[acc_i] not in ("", "N/A")
        assert r[type_i] in ("yes", "no")
    for r in errors:
        assert r[acc_i] == "N/A" and r[strain_i] == "N/A" and r[type_i] == "N/A"


# ── F4: LOO calibration index mirrors deployed index membership ─────────

def test_f4_loo_excludes_unmapped_records(pipeline):
    # mini_ref.fasta has exactly 1 record (UNMAP01) absent from the mapping
    out = pipeline["calibrate"].stdout
    assert "excluding 1 unmapped record(s)" in out
    assert pipeline["calibrate"].returncode == 0


# ── F5: build-index accepts --mapping ───────────────────────────────────

def test_f5_build_index_help_shows_mapping():
    proc = _run(["build-index", "--help"], cwd=SRC_DIR)
    assert "--mapping" in proc.stdout


def test_f5_build_index_custom_mapping_filters_unmapped(tmp_path):
    shutil.copy(os.path.join(FIXTURES, "mini_ref.fasta"), tmp_path / "mini_ref.fasta")
    shutil.copy(os.path.join(FIXTURES, "mini_ref_reporting_map.csv"),
                tmp_path / "custom_map.csv")
    proc = _run(["build-index", "mini_ref.fasta", "-k", "9",
                 "--mapping", "custom_map.csv"], cwd=tmp_path)
    assert "Skipping 1 unmapped record(s)" in proc.stdout


# ── F6: error rows counted in confidence_counts ─────────────────────────

def test_f6_error_rows_counted_in_stats(pipeline):
    with open(pipeline["stats_json"], encoding="utf-8") as f:
        stats = json.load(f)
    counts = stats["confidence_counts"]
    assert set(counts) == {"high", "moderate", "low", "error"}
    assert counts["error"] == 1  # query_junk retrieves nothing
    assert sum(counts.values()) == stats["total_sequences"]


# ── F7: int32 aligner must be bit-identical to the int64 golden ─────────

@pytest.mark.parametrize("name", [
    "near_identical", "divergent", "length_offset",
    "revcomp_mismatch", "homopolymer",
])
def test_f7_alignment_bit_identical_to_int64_golden(name):
    fx_dir = os.path.join(TESTS_DIR, "fixtures")
    if fx_dir not in sys.path:
        sys.path.insert(0, fx_dir)
    import align_golden_review_b as g
    a, b = g.PAIRS[name]
    exp_score, exp_xa, exp_yb, exp_k2p = g.GOLDEN[name]
    score, xa, yb = m.align_semiglobal_banded(a, b)
    assert score == exp_score
    assert xa == exp_xa
    assert yb == exp_yb
    assert m.k2p_from_pairwise(xa, yb) == exp_k2p


# ── F8: run.log carries at most 1 [PROGRESS] line per 10 queries ────────

def test_f8_progress_log_not_per_query(pipeline, tmp_path_factory):
    work = tmp_path_factory.mktemp("f8")
    for fn in ("mini_ref.fasta", "mini_ref_reporting_map.csv"):
        shutil.copy(os.path.join(FIXTURES, fn), work / fn)
    # 25 copies of the near-match query
    with open(os.path.join(FIXTURES, "mini_query.fasta"), encoding="utf-8") as f:
        lines = f.read().splitlines()
    near_seq = lines[1]
    with open(work / "many_query.fasta", "w", encoding="utf-8") as f:
        for i in range(25):
            f.write(f">q{i}\n{near_seq}\n")
    # T2: the pipeline's quantile file, identified under rc6 (same as `pipeline`).
    shutil.copy(pipeline["dir"] / "mini_ref_thresholds_quantile.json",
                work / "mini_ref_thresholds_quantile.json")
    for fn in os.listdir(pipeline["dir"]):
        # BL-5b: build-index writes .barcodeid.npz now; accept either artifact.
        if fn.endswith("_index.pkl.gz") or fn.endswith("_index.barcodeid.npz"):
            shutil.copy(pipeline["dir"] / fn, work / fn)
    _run(["identify", "many_query.fasta", "--ref", "mini_ref.fasta",
          "--output-dir", "res"], cwd=work, env_extra={"ITS_DECISION_RULE": "rc6"})
    with open(work / "res" / "many_query_run.log", encoding="utf-8") as f:
        n_progress = sum(1 for ln in f if ln.startswith("[PROGRESS]"))
    assert n_progress <= 4, n_progress  # 25 queries -> lines at 10, 20, 25


# ── F9: invalid env values fail fast, naming the variable ───────────────

def test_f9_bad_env_float_names_variable():
    env = os.environ.copy()
    env["BARCODEID_K2P_MAX"] = "abc"
    proc = subprocess.run(
        [sys.executable, "-c", "import barcodeid_engine"],
        cwd=SRC_DIR, env=env, capture_output=True, text=True,
    )
    assert proc.returncode != 0
    assert "BARCODEID_K2P_MAX" in proc.stderr
    assert "CONFIG ERROR" in proc.stderr


def test_f9_bad_env_int_names_variable():
    env = os.environ.copy()
    env["ITS_CALIB_MIN_CLASS"] = "5.5"
    proc = subprocess.run(
        [sys.executable, "-c", "import barcodeid_engine"],
        cwd=SRC_DIR, env=env, capture_output=True, text=True,
    )
    assert proc.returncode != 0
    assert "ITS_CALIB_MIN_CLASS" in proc.stderr


# ── F10: extract_accession handles whitespace before the first pipe ─────

@pytest.mark.parametrize("fasta_id,expected", [
    ("AB123|X_y|s", "AB123"),
    ("AB123 note|X_y|s", "AB123"),
    ("AB123 note text", "AB123"),
    ("AB123", "AB123"),
])
def test_f10_extract_accession(fasta_id, expected):
    assert m.extract_accession(fasta_id) == expected
