"""Acceptance tests for engine v2.1 Phase 1 backlog items (BL-4, BL-6a, BL-7).

Reuses the synthetic mini fixture from review B (tests/fixtures/mini_ref.fasta)
and drives the real CLI as subprocesses, same approach as
test_barcodeid_engine_review_b.py.
"""
import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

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
def built_ref(tmp_path_factory):
    """Mini fixture with index + thresholds built once for the session."""
    work = tmp_path_factory.mktemp("v21_ref")
    for fn in ("mini_ref.fasta", "mini_ref_reporting_map.csv", "mini_query.fasta"):
        shutil.copy(os.path.join(FIXTURES, fn), work / fn)
    _run(["build-index", "mini_ref.fasta", "-k", "9"], cwd=work)
    _run(["calibrate", "mini_ref.fasta"], cwd=work)
    return work


def _copy_ref(built_ref, dst):
    for fn in os.listdir(built_ref):
        if os.path.isfile(built_ref / fn):
            shutil.copy(built_ref / fn, dst / fn)


# ═══ BL-4: --jsonl detailed per-query output ═══════════════════════════

def test_bl4_jsonl_flag_in_help():
    proc = _run(["identify", "--help"], cwd=SRC_DIR)
    assert "--jsonl" in proc.stdout


def test_bl4_csv_identical_and_jsonl_valid(built_ref, tmp_path):
    _copy_ref(built_ref, tmp_path)
    _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
          "--output-dir", "res_plain"], cwd=tmp_path)
    _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
          "--output-dir", "res_jsonl", "--jsonl"], cwd=tmp_path)

    csv_plain = (tmp_path / "res_plain" / "mini_query_result.csv").read_bytes()
    csv_jsonl = (tmp_path / "res_jsonl" / "mini_query_result.csv").read_bytes()
    assert csv_plain == csv_jsonl, "--jsonl must not change the CSV output"

    assert not (tmp_path / "res_plain" / "mini_query_result.jsonl").exists(), \
        "JSONL must be off by default"

    jsonl_path = tmp_path / "res_jsonl" / "mini_query_result.jsonl"
    assert jsonl_path.exists()
    with open(jsonl_path, encoding="utf-8") as f:
        lines = [ln for ln in f.read().splitlines() if ln.strip()]
    # mini_query.fasta = 3 queries (near-match, junk -> error, revcomp)
    assert len(lines) == 3
    records = [json.loads(ln) for ln in lines]  # every line must parse strictly
    statuses = [r.get("status") for r in records]
    assert statuses.count("success") == 2
    assert sum(1 for s in statuses if s != "success") == 1
    for r in records:
        assert "sample" in r and r["sample"]
    # success records carry the full run_query payload
    for r in records:
        if r.get("status") == "success":
            for key in ("species", "complex", "genus", "barcoding",
                        "primary_level", "primary_name"):
                assert key in r, f"missing {key} in JSONL success record"
    # no bare NaN/Infinity anywhere (json.loads above would have accepted
    # them via its lenient default -- check the raw text too)
    raw = jsonl_path.read_text(encoding="utf-8")
    assert "NaN" not in raw and "Infinity" not in raw


def test_bl4_sanitizer_replaces_nonfinite():
    dirty = {"a": float("nan"), "b": [1.0, float("inf")],
             "c": {"d": float("-inf"), "e": "x"}, "f": (float("nan"),)}
    clean = m._json_sanitize(dirty)
    assert clean == {"a": None, "b": [1.0, None], "c": {"d": None, "e": "x"},
                     "f": [None]}
    json.dumps(clean)  # must not raise, must be strict-parseable


# ═══ BL-6a: gzip FASTA support + full-whitespace stripping ══════════════

def test_bl6a_read_fasta_gzip_identical(tmp_path):
    src = os.path.join(FIXTURES, "mini_ref.fasta")
    gz = tmp_path / "mini_ref.fasta.gz"
    with open(src, "rb") as fin, gzip.open(gz, "wb") as fout:
        fout.write(fin.read())
    assert m.read_fasta(str(gz)) == m.read_fasta(src)


def test_bl6a_magic_bytes_not_extension(tmp_path):
    # gzipped content but named .fasta -> must still decompress
    src = os.path.join(FIXTURES, "mini_ref.fasta")
    disguised = tmp_path / "disguised.fasta"
    with open(src, "rb") as fin, gzip.open(disguised, "wb") as fout:
        fout.write(fin.read())
    assert m.read_fasta(str(disguised)) == m.read_fasta(src)


def test_bl6a_identify_gzip_query_identical(built_ref, tmp_path):
    _copy_ref(built_ref, tmp_path)
    with open(tmp_path / "mini_query.fasta", "rb") as fin, \
         gzip.open(tmp_path / "mini_query_gz.fasta.gz", "wb") as fout:
        fout.write(fin.read())
    _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
          "--output-dir", "res_plain"], cwd=tmp_path)
    _run(["identify", "mini_query_gz.fasta.gz", "--ref", "mini_ref.fasta",
          "--output-dir", "res_gz"], cwd=tmp_path)

    def rows(p):
        with open(p, newline="", encoding="utf-8-sig") as f:
            return list(csv.reader(f))
    plain = rows(tmp_path / "res_plain" / "mini_query_result.csv")
    # splitext strips only the final ".gz", so the output base keeps ".fasta"
    gz = rows(tmp_path / "res_gz" / "mini_query_gz.fasta_result.csv")
    assert plain == gz


def test_bl6a_tab_in_sequence_lines_stripped(tmp_path):
    seq_a = "ACGT" * 30
    dirty = tmp_path / "tabbed.fasta"
    # tab and space INSIDE sequence lines
    dirty.write_text(">rec1\nACGT\tACGT ACGT\n" + seq_a + "\n", encoding="utf-8")
    recs = m.read_fasta(str(dirty))
    assert recs == [("rec1", "ACGTACGTACGT" + seq_a)]
    assert "\t" not in recs[0][1] and " " not in recs[0][1]


# ═══ BL-7: magic numbers -> thresholds["default"] keys ══════════════════

def _cx_results():
    """Two complexes, best at d=0.001, runner at 0.006 -> delta=0.005."""
    return [
        {"species_key": "A_one", "d_min": 0.001, "genus": "A",
         "complex_name": "A_one_cpx"},
        {"species_key": "A_two", "d_min": 0.006, "genus": "A",
         "complex_name": "A_two_cpx"},
    ]


def _genus_results():
    """Pivot genus at d=0.001, nearest other genus at 0.011 -> delta=0.010."""
    return [
        {"species_key": "A_one", "d_min": 0.001, "genus": "A",
         "complex_name": None},
        {"species_key": "B_one", "d_min": 0.011, "genus": "B",
         "complex_name": None},
    ]


def test_bl7_sep_denominator_complex():
    default = m._evaluate_complex_level(_cx_results(), {}, "A")
    # delta=0.005, default denom 0.010 -> sep_factor 0.5
    assert default["confidence_score"] == round(0.88 * (0.7 + 0.3 * 0.5) * 100, 2)
    tuned = m._evaluate_complex_level(
        _cx_results(), {"default": {"sep_denominator_complex": 0.005}}, "A")
    # denom 0.005 -> sep_factor 1.0
    assert tuned["confidence_score"] == round(0.88 * 1.0 * 100, 2)
    assert tuned["confidence_score"] != default["confidence_score"]


def test_bl7_sep_denominator_genus():
    thr_base = {"default": {"tau_out_reject": 0.08}}
    default = m._evaluate_genus_level(_genus_results(), "A", thr_base)
    # delta=0.010, default denom 0.020 -> sep_factor 0.5
    assert default["confidence_score"] == round(0.95 * (0.8 + 0.2 * 0.5) * 100, 2)
    thr_tuned = {"default": {"tau_out_reject": 0.08,
                             "sep_denominator_genus": 0.010}}
    tuned = m._evaluate_genus_level(_genus_results(), "A", thr_tuned)
    assert tuned["confidence_score"] == round(0.95 * 1.0 * 100, 2)
    assert tuned["confidence_score"] != default["confidence_score"]


def test_bl7_tier_cutoffs():
    assert m._conf_tier(0.90, {}) == "high"
    assert m._conf_tier(0.80, {}) == "moderate"
    assert m._conf_tier(0.70, {}) == "low"
    strict = {"default": {"tier_high": 95.0, "tier_moderate": 85.0}}
    assert m._conf_tier(0.90, strict) == "moderate"
    assert m._conf_tier(0.80, strict) == "low"


def test_bl7_intra_quantile_config():
    assert m._intra_quantile_for_genus("Fusarium", {}) == 0.95
    assert m._intra_quantile_for_genus("Malassezia", {}) == 0.95
    assert m._intra_quantile_for_genus("Candida", {}) == 0.98
    custom = {"calib_high_intra_quantile_genera": ["Candida"],
              "intra_quantile_special": 0.90,
              "intra_quantile_default": 0.99}
    assert m._intra_quantile_for_genus("Candida", custom) == 0.90
    assert m._intra_quantile_for_genus("Fusarium", custom) == 0.99


# ═══ BL-5a: shim parity — frozen public-API contract ════════════════════

# The complete namespace barcodeid_engine exposed before the package split (design
# gate section 2). Every name here must stay importable from the shim; a
# missing name is fixed in the SHIM, never by editing old tests.
SHIM_API = [
    # config
    "VERSION", "_env_float", "_env_int", "ABSOLUTE_GENUS_MAX", "_IUPAC",
    "K2P_SATURATION_CEILING", "MIN_SEQUENCE_LENGTH", "MAX_SEQUENCE_LENGTH",
    "MAX_N_PERCENT", "MIN_GC_PERCENT", "MAX_GC_PERCENT",
    "LOW_COMPLEXITY_THRESHOLD", "QUERY_MIN_SEQUENCE_LENGTH",
    "QUERY_MAX_SEQUENCE_LENGTH", "QUERY_MAX_N_PERCENT",
    "ORIENTATION_PROBE_MIN_MARGIN", "CALIB_MIN_CLASS_SUPPORT",
    "DEFAULT_STOPWORD_DF_FRAC",
    # io_fasta
    "_open_text_auto", "read_fasta", "read_queries_generic", "looks_like_seq",
    "_is_fasta_text", "_json_sanitize", "write_jsonl", "extract_accession",
    "normalize_sample_id", "genus_from_key", "quantile_from_sorted",
    "get_ref_basename", "resolve_ref_files",
    # kmer_index
    "_RC", "_VALID", "rc", "only_acgt", "KmerIndex", "_read_index_params",
    "load_index", "save_index",
    # align
    "align_semiglobal_banded", "probe_orientation", "best_oriented_alignment",
    "k2p_from_pairwise",
    # metadata
    "read_reporting_map", "_is_type_strain", "build_metadata",
    "parse_species_from_header", "extract_strain",
    "generate_reporting_map_template",
    # evaluate
    "_default_thr", "_conf_tier", "_intra_quantile_for_genus",
    "_tau_out_of_genus", "_get_taus_for_key", "_select_pivot_genus",
    "_evaluate_species_level", "_cap_tau_complex", "_evaluate_complex_level",
    "_evaluate_genus_level", "_get_decision_thresholds", "run_query",
    "_calibrated_confidence", "_LEVEL_ORDER", "_get_tau_abstain",
    "_abstain_downgrade", "_sanitize_tau_out",
    # calibrate
    "_partition_references", "_finite_k2p_pair", "_pava_nondecreasing",
    "_fit_isotonic_decreasing", "_calib_predict",
    "_expected_calibration_error", "_calibration_cv_metrics",
    "_constant_within_decision_range", "_degenerate_reason",
    "_curve_is_usable", "_build_calibration_artifact",
    # qc
    "safe_div", "gc_content", "single_base_max_fraction",
    "load_length_cap_exceptions", "check_sequence_quality",
    "check_ref_quality",
    # cli
    "print_header", "print_section", "print_error", "print_success",
    "cmd_generate_mapping", "cmd_build_database", "_build_eval_ids",
    "_kmer_eval_at_k", "cmd_find_best_k", "cmd_build_index", "cmd_calibrate",
    "cmd_identify", "_ALLOWED_EXT", "_resolve_input_path", "cmd_simple_mode",
    "main",
]


def test_bl5a_shim_parity():
    missing = [name for name in SHIM_API if not hasattr(m, name)]
    assert not missing, f"shim barcodeid_engine lost public names: {missing}"


# ═══ BL-5b: index format v2 ═════════════════════════════════════════════

import pickle  # noqa: E402
import warnings as _warnings  # noqa: E402


def _mini_records():
    return m.read_fasta(os.path.join(FIXTURES, "mini_ref.fasta"))


def _build_ki(records):
    ki = m.KmerIndex(k=9, canonical=True, stride=1, stopword_df_frac=1.0)
    ki.build(records)
    return ki, dict(records)


def test_bl5b_roundtrip_ranked_identical(tmp_path):
    records = _mini_records()
    ki, ref_db = _build_ki(records)
    p = tmp_path / "mini.barcodeid.npz"
    m.save_index(str(p), ki, ref_db)
    ki2, ref_db2 = m.load_index(str(p))
    assert ref_db2 == ref_db
    assert (ki2.k, ki2.stride, ki2.stop, ki2.canonical, ki2.N) == \
           (ki.k, ki.stride, ki.stop, ki.canonical, ki.N)
    assert ki2.df == ki.df
    assert ki2._idf == ki._idf  # exact float equality (recomputed from df/N)
    for sid, seq in records:
        assert ki2.query(seq, top_k=50) == ki.query(seq, top_k=50), sid


def test_bl5b_tie_order_preserved_across_formats(tmp_path):
    # D2: two references with the SAME sequence under different sids tie
    # exactly on retrieval score; their relative order must be identical
    # in-memory, after npz round-trip, and from a legacy pickle.
    records = _mini_records()
    dup_seq = records[0][1]
    records = records + [("ZDUP01|Dup_one|s1", dup_seq), ("ZDUP02|Dup_two|s2", dup_seq)]
    ki, ref_db = _build_ki(records)

    npz = tmp_path / "tie.barcodeid.npz"
    m.save_index(str(npz), ki, ref_db)
    ki_npz, _ = m.load_index(str(npz))

    pkl = tmp_path / "tie_k9_index.pkl.gz"
    with gzip.open(pkl, "wb") as f:
        pickle.dump({"ki": ki, "ref_db": ref_db}, f)
    with _warnings.catch_warnings():
        _warnings.simplefilter("ignore", DeprecationWarning)
        ki_pkl, _ = m.load_index(str(pkl))

    ranked_mem = ki.query(dup_seq, top_k=50)
    ranked_npz = ki_npz.query(dup_seq, top_k=50)
    ranked_pkl = ki_pkl.query(dup_seq, top_k=50)

    # the fixture must actually contain a tie, or this test proves nothing
    scores = dict(ranked_mem)
    tied = [sid for sid in scores
            if sid in (records[0][0], "ZDUP01|Dup_one|s1", "ZDUP02|Dup_two|s2")]
    assert len(tied) == 3
    assert len({scores[s] for s in tied}) == 1, "expected an exact score tie"

    assert ranked_mem == ranked_npz == ranked_pkl


def test_bl5b_legacy_pickle_warns_and_loads(tmp_path):
    records = _mini_records()
    ki, ref_db = _build_ki(records)
    pkl = tmp_path / "legacy_k9_index.pkl.gz"
    with gzip.open(pkl, "wb") as f:
        pickle.dump({"ki": ki, "ref_db": ref_db}, f)
    with pytest.warns(DeprecationWarning, match="legacy pickle index"):
        ki2, ref_db2 = m.load_index(str(pkl))
    assert ref_db2 == ref_db
    q = records[0][1]
    assert ki2.query(q, top_k=50) == ki.query(q, top_k=50)


def test_bl5b_corrupt_and_unknown_fail_closed(tmp_path):
    junk = tmp_path / "junk.barcodeid.npz"
    junk.write_bytes(b"this is not an index at all")
    with pytest.raises(SystemExit, match="Unrecognized or corrupt index"):
        m.load_index(str(junk))
    # truncated gzip
    trunc = tmp_path / "trunc.pkl.gz"
    trunc.write_bytes(bytes([31, 139]) + b"\x00\x01")
    with pytest.raises(SystemExit, match="Unrecognized or corrupt index"):
        with _warnings.catch_warnings():
            _warnings.simplefilter("ignore", DeprecationWarning)
            m.load_index(str(trunc))


def test_bl5b_future_format_version_fails_closed(tmp_path):
    import numpy as np
    meta = {"format_version": 99, "k": 9, "stride": 1,
            "stopword_df_frac": 1.0, "canonical": True, "N": 0}
    p = tmp_path / "future.barcodeid.npz"
    np.savez_compressed(
        p, meta_json=np.frombuffer(json.dumps(meta).encode(), dtype=np.uint8))
    with pytest.raises(SystemExit, match="format_version 99"):
        m.load_index(str(p))


def test_bl5b_identify_csv_byte_identical_old_vs_new_format(built_ref, tmp_path):
    # New-format run: built_ref already carries the .barcodeid.npz from build-index
    new_dir = tmp_path / "new"; new_dir.mkdir()
    _copy_ref(built_ref, new_dir)
    _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
          "--output-dir", "res"], cwd=new_dir)

    # Legacy run: same dir contents but the index replaced by a gzip pickle.
    # BL-1: a genuine legacy deployment predates the manifest entirely, so
    # drop it too -- with a manifest present but naming the (now-removed)
    # .barcodeid.npz, identify would correctly refuse the mismatch (see
    # test_bl1_manifest_names_different_index_stops).
    old_dir = tmp_path / "old"; old_dir.mkdir()
    _copy_ref(built_ref, old_dir)
    npz = next(fn for fn in os.listdir(old_dir) if fn.endswith("_index.barcodeid.npz"))
    ki, ref_db = m.load_index(str(old_dir / npz))
    os.remove(old_dir / npz)
    manifest_file = old_dir / "mini_ref_manifest.json"
    if manifest_file.exists():
        os.remove(manifest_file)
    with gzip.open(old_dir / "mini_ref_k9_index.pkl.gz", "wb") as f:
        pickle.dump({"ki": ki, "ref_db": ref_db}, f)
    _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
          "--output-dir", "res"], cwd=old_dir)

    new_csv = (new_dir / "res" / "mini_query_result.csv").read_bytes()
    old_csv = (old_dir / "res" / "mini_query_result.csv").read_bytes()
    assert new_csv == old_csv


# ═══ BL-1: manifest SHA-256 chain ════════════════════════════════════════

def test_bl1_manifest_has_four_entries(built_ref):
    manifest_path = built_ref / "mini_ref_manifest.json"
    assert manifest_path.exists()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert set(manifest.keys()) == {
        "ref_fasta", "reporting_map", "index", "thresholds", "engine_version"}
    # A3/BL-1: engine_version is a top-level string, not a per-artifact
    # {path, sha256, size, mtime} entry -- checked separately below.
    assert manifest["engine_version"] == m.VERSION
    for name, entry in manifest.items():
        if name == "engine_version":
            continue
        assert set(entry.keys()) == {"path", "sha256", "size", "mtime"}
        assert len(entry["sha256"]) == 64
        assert entry["size"] > 0


def test_bl1_manifest_missing_engine_version_warns_not_fails(built_ref, tmp_path):
    """A3: a manifest written before engine_version existed must keep
    verifying exactly as before (warn, never fail) -- backward compatible
    with manifests already on disk (e.g. release/)."""
    work = tmp_path / "oldmanifest"; work.mkdir()
    _copy_ref(built_ref, work)
    manifest_path = work / "mini_ref_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    del manifest["engine_version"]
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    proc = _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
                 "--output-dir", "res"], cwd=work)
    assert proc.returncode == 0
    # warnings.warn (io_fasta.verify_manifest) goes to stderr, not the
    # cli.py "⚠ WARNING" print()s which go to stdout.
    assert "engine_version" in proc.stderr


def test_bl1_tampered_reporting_map_stops_naming_file(built_ref, tmp_path):
    work = tmp_path / "tampered"; work.mkdir()
    _copy_ref(built_ref, work)
    with open(work / "mini_ref_reporting_map.csv", "a", encoding="utf-8") as f:
        f.write("\n")  # one extra byte -> hash changes, row count unaffected
    proc = _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
                 "--output-dir", "res"], cwd=work, check=False)
    assert proc.returncode != 0
    assert "reporting_map" in proc.stdout
    assert "hash mismatch" in proc.stdout


def test_bl1_no_verify_overrides_and_warns(built_ref, tmp_path):
    work = tmp_path / "noverify"; work.mkdir()
    _copy_ref(built_ref, work)
    with open(work / "mini_ref_reporting_map.csv", "a", encoding="utf-8") as f:
        f.write("\n")
    proc = _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
                 "--output-dir", "res", "--no-verify"], cwd=work)
    assert proc.returncode == 0
    assert "--no-verify" in proc.stdout and "skipping manifest" in proc.stdout


def test_bl1_no_manifest_warns_and_runs(built_ref, tmp_path):
    work = tmp_path / "nomanifest"; work.mkdir()
    _copy_ref(built_ref, work)
    os.remove(work / "mini_ref_manifest.json")
    proc = _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
                 "--output-dir", "res"], cwd=work)
    assert proc.returncode == 0
    assert "no manifest" in proc.stdout and "unverified artifacts" in proc.stdout


def test_bl1_manifest_names_different_index_stops(built_ref, tmp_path):
    """The mtime-based resolve_ref_files pick can diverge from what the
    manifest actually names -- e.g. a fresh but not-yet-calibrated rebuild
    sitting next to the index the manifest (and thresholds) were built
    against. That must stop, naming both files, not silently pick one."""
    work = tmp_path / "indexmismatch"; work.mkdir()
    _copy_ref(built_ref, work)
    npz = next(fn for fn in os.listdir(work) if fn.endswith("_index.barcodeid.npz"))
    ki, ref_db = m.load_index(str(work / npz))
    # a second, newer index under a different name than the manifest records
    import time as _time
    _time.sleep(0.05)
    m.save_index(str(work / "mini_ref_k9_v2_index.barcodeid.npz"), ki, ref_db)
    proc = _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
                 "--output-dir", "res"], cwd=work, check=False)
    assert proc.returncode != 0
    assert npz in proc.stdout
    assert "mini_ref_k9_v2_index.barcodeid.npz" in proc.stdout


def test_bl1_verify_happens_before_index_is_touched(built_ref, tmp_path):
    """A corrupt index must not even be opened/parsed if a DIFFERENT
    manifest entry (reporting_map) already fails verification -- proves the
    check runs before load_index, not interleaved with it."""
    work = tmp_path / "orderchk"; work.mkdir()
    _copy_ref(built_ref, work)
    with open(work / "mini_ref_reporting_map.csv", "a", encoding="utf-8") as f:
        f.write("\n")
    npz = next(fn for fn in os.listdir(work) if fn.endswith("_index.barcodeid.npz"))
    (work / npz).write_bytes(b"not a valid index file at all")
    proc = _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
                 "--output-dir", "res"], cwd=work, check=False)
    assert proc.returncode != 0
    # the reporting_map problem must be what's reported, not an index-parse crash
    assert "reporting_map" in proc.stdout
    assert "hash mismatch" in proc.stdout
    assert "Cannot load index" not in proc.stdout


# ═══ B0.1: --ref omitted defaults to the data/ref.fasta manifest chain,
#     not the old unverified v1 flat layout ═══════════════════════════════

@pytest.fixture(scope="session")
def built_default_ref(tmp_path_factory):
    """Same mini fixture as `built_ref`, but built AS data/ref.fasta so a
    bare `identify` (no --ref) resolves to it -- the new default target."""
    work = tmp_path_factory.mktemp("v21_default_ref")
    data_dir = work / "data"; data_dir.mkdir()
    shutil.copy(os.path.join(FIXTURES, "mini_ref.fasta"), data_dir / "ref.fasta")
    shutil.copy(os.path.join(FIXTURES, "mini_ref_reporting_map.csv"),
                data_dir / "ref_reporting_map.csv")
    shutil.copy(os.path.join(FIXTURES, "mini_query.fasta"), work / "mini_query.fasta")
    _run(["build-index", str(Path("data") / "ref.fasta"), "-k", "9"], cwd=work)
    _run(["calibrate", str(Path("data") / "ref.fasta")], cwd=work)
    return work


def test_b01_identify_no_ref_defaults_to_data_ref_chain(built_default_ref, tmp_path):
    work = tmp_path / "default"; work.mkdir()
    shutil.copytree(built_default_ref / "data", work / "data")
    shutil.copy(built_default_ref / "mini_query.fasta", work / "mini_query.fasta")
    proc = _run(["identify", "mini_query.fasta", "--output-dir", "res"], cwd=work)
    assert proc.returncode == 0
    assert str(Path("data") / "ref_k9_index.barcodeid.npz") in proc.stdout
    assert "no manifest" not in proc.stdout  # the chain's manifest was found and used
    assert (work / "res" / "mini_query_result.csv").exists()


def test_b01_identify_no_ref_still_verifies_manifest(built_default_ref, tmp_path):
    """The default path must not be a quieter way to skip BL-1 verification --
    a tampered chain file is caught exactly as it would be with --ref given."""
    work = tmp_path / "default_tampered"; work.mkdir()
    shutil.copytree(built_default_ref / "data", work / "data")
    shutil.copy(built_default_ref / "mini_query.fasta", work / "mini_query.fasta")
    with open(work / "data" / "ref_reporting_map.csv", "a", encoding="utf-8") as f:
        f.write("\n")
    proc = _run(["identify", "mini_query.fasta", "--output-dir", "res"],
                cwd=work, check=False)
    assert proc.returncode != 0
    assert "reporting_map" in proc.stdout
    assert "hash mismatch" in proc.stdout


def test_b01_identify_no_ref_and_no_chain_fails_clearly(tmp_path):
    """No silent fallback to the old v1 flat layout when data/ref.fasta's
    chain is simply absent -- a named, non-zero-exit error instead."""
    work = tmp_path / "nochain"; work.mkdir()
    (work / "q.fasta").write_text(">q1\nACGTACGTACGT\n", encoding="utf-8")
    proc = _run(["identify", "q.fasta", "--output-dir", "res"], cwd=work, check=False)
    assert proc.returncode != 0
    assert "Cannot load index" in proc.stdout
    assert "ref_k9_index" in proc.stdout or "ref_k" in proc.stdout


def test_b01_legacy_v1_paths_opt_in_warns_and_skips_verify(tmp_path):
    """--legacy-v1-paths is the only way back to the pre-manifest flat
    layout (index/kmer_index.pkl.gz, models/thresholds.json,
    data/reporting_map.csv); it must warn and must not attempt manifest
    verification against that layout (which was never manifest-tracked)."""
    work = tmp_path / "legacy"; work.mkdir()
    (work / "index").mkdir(); (work / "models").mkdir(); (work / "data").mkdir()
    (work / "q.fasta").write_text(">q1\nACGTACGTACGT\n", encoding="utf-8")
    proc = _run(["identify", "q.fasta", "--legacy-v1-paths", "--output-dir", "res"],
                cwd=work, check=False)
    assert "--legacy-v1-paths" in proc.stdout
    assert "not manifest-verified" in proc.stdout
    assert "no manifest for" not in proc.stdout  # verify block must not run at all
    # the legacy paths don't exist in this fixture -- fails on the missing
    # files themselves (D65-3: named, before anything is loaded), not on
    # manifest verification
    assert proc.returncode != 0
    assert "not found" in proc.stdout
    assert "index/kmer_index.pkl.gz" in proc.stdout  # literal path, as hardcoded in cli.py


# ═══ B1.1 (roadmap 2.3): complex_status="pending" singleton complexes ══════

def _write_pending_map(work, extra_rows_csv: str):
    """Copy the known-good mini_ref.fasta unchanged (so QC/accession-coverage
    always pass) and write a reporting_map with an extra complex_status
    column, whose value for each row is given verbatim by the caller."""
    shutil.copy(os.path.join(FIXTURES, "mini_ref.fasta"), work / "mini_ref.fasta")
    header = "accession,binomial,genus,complex,strain,complex_status\n"
    (work / "mini_ref_reporting_map.csv").write_text(header + extra_rows_csv,
                                                       encoding="utf-8")


# All 8 mini_ref.fasta accessions must be covered or "not in mapping" fires.
_BASE_ROWS = [
    ("ALP001", "Alphagenus_one", "Alphagenus", "CBS_100.01 (T)"),
    ("ALP002", "Alphagenus_one", "Alphagenus", "CBS_100.02"),
    ("ALP003", "Alphagenus_two", "Alphagenus", "CBS_200.01 (T) [ITSx_trimmed]"),
    ("ALP004", "Alphagenus_three", "Alphagenus", "CBS_300.01"),
    ("BET001", "Betagenus_one", "Betagenus", "IFM_50001TYPE"),
    ("BET002", "Betagenus_one", "Betagenus", "IFM_50002"),
    ("BET003", "Betagenus_two", "Betagenus", "IFM_60001"),
    ("UNMAP01", "Gammagenus_stray", "Gammagenus", "XX_1"),
]


def _rows_csv(cx_by_acc: dict, status_by_acc: dict) -> str:
    lines = []
    for acc, sp, genus, strain in _BASE_ROWS:
        lines.append(f"{acc},{sp},{genus},{cx_by_acc.get(acc, '')},{strain},"
                     f"{status_by_acc.get(acc, '')}")
    return "\n".join(lines) + "\n"


def test_b11_singleton_pending_builds_with_warning(tmp_path):
    work = tmp_path / "pending_singleton"; work.mkdir()
    csv = _rows_csv({"ALP004": "Alphagenus_three_cpx"},
                    {"ALP004": "pending"})
    _write_pending_map(work, csv)
    proc = _run(["build-database", "mini_ref.fasta"], cwd=work)
    assert "Validation errors" not in proc.stdout
    assert "entries" in proc.stdout and "complexes" in proc.stdout  # success summary printed
    assert "Alphagenus_three_cpx" in proc.stdout
    assert "pending expansion" in proc.stdout


def test_b11_singleton_without_pending_still_errors(tmp_path):
    """Baseline behaviour (pre-B1.1) must be unchanged when the flag is absent."""
    work = tmp_path / "singleton_no_flag"; work.mkdir()
    csv = _rows_csv({"ALP004": "Alphagenus_three_cpx"}, {})
    _write_pending_map(work, csv)
    proc = _run(["build-database", "mini_ref.fasta"], cwd=work, check=False)
    assert "Validation errors" in proc.stdout
    assert "Alphagenus_three_cpx' has only 1 species (need" in proc.stdout


def test_b11_bad_complex_suffix_still_errors(tmp_path):
    """Unrelated pre-existing hard-error (wrong _cpx suffix) must be untouched."""
    work = tmp_path / "bad_suffix"; work.mkdir()
    csv = _rows_csv({"ALP001": "Alphagenus_one_group", "ALP002": "Alphagenus_one_group"}, {})
    _write_pending_map(work, csv)
    proc = _run(["build-database", "mini_ref.fasta"], cwd=work, check=False)
    assert "Validation errors" in proc.stdout
    assert "must end with '_cpx'" in proc.stdout


def test_b11_mapping_without_new_column_unchanged(tmp_path):
    """A mapping with no complex_status column at all (every shipped map
    today) must behave byte-identically to before B1.1: a genuine singleton
    still hard-errors, a normal >=2-species complex still passes silently."""
    work = tmp_path / "no_column"; work.mkdir()
    shutil.copy(os.path.join(FIXTURES, "mini_ref.fasta"), work / "mini_ref.fasta")
    lines = ["accession,binomial,genus,complex,strain"]
    for acc, sp, genus, strain in _BASE_ROWS:
        cx = "Alphagenus_pair_cpx" if acc in ("ALP001", "ALP003") else ""
        lines.append(f"{acc},{sp},{genus},{cx},{strain}")
    (work / "mini_ref_reporting_map.csv").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    proc = _run(["build-database", "mini_ref.fasta"], cwd=work)
    assert "Validation errors" not in proc.stdout
    assert "entries" in proc.stdout


def test_b11_typo_in_complex_status_hard_errors(tmp_path):
    """Anything other than the exact, case-sensitive string 'pending' is a
    typo, not a second valid marker -- must hard-error, never silently pass
    or silently grant pending status."""
    work = tmp_path / "typo"; work.mkdir()
    csv = _rows_csv({"ALP004": "Alphagenus_three_cpx"}, {"ALP004": "Pending"})
    _write_pending_map(work, csv)
    proc = _run(["build-database", "mini_ref.fasta"], cwd=work, check=False)
    assert "Validation errors" in proc.stdout
    assert "complex_status must be exactly 'pending'" in proc.stdout
    assert "'Pending'" in proc.stdout


def test_b11_eligible_complex_not_auto_activated_warns(tmp_path):
    """A complex with >= 2 species that still carries complex_status=pending
    must NOT be silently activated by species count alone -- warn instead,
    naming the flag as the thing to remove."""
    work = tmp_path / "eligible"; work.mkdir()
    # ALP001 (Alphagenus_one) + ALP003 (Alphagenus_two): two DIFFERENT
    # species, so this complex genuinely has >= 2 species already.
    csv = _rows_csv({"ALP001": "Alphagenus_pair_cpx", "ALP003": "Alphagenus_pair_cpx"},
                    {"ALP001": "pending", "ALP003": "pending"})
    _write_pending_map(work, csv)
    proc = _run(["build-database", "mini_ref.fasta"], cwd=work)
    assert "Validation errors" not in proc.stdout
    assert "eligible to activate" in proc.stdout
    assert "Alphagenus_pair_cpx" in proc.stdout


def test_b11_metadata_nulls_complex_for_pending_singleton():
    ref_db = {"A1": "ACGT", "A2": "ACGT"}
    rows = [
        {"accession": "A1", "binomial": "Testus alpha", "genus": "Testus",
         "complex": "Testus_alpha_cpx", "strain": "", "complex_status": "pending"},
        {"accession": "A2", "binomial": "Testus beta", "genus": "Testus",
         "complex": "", "strain": ""},
    ]
    with pytest.warns(UserWarning, match="pending expansion"):
        meta = m.build_metadata(ref_db, rows)
    assert meta["A1"]["complex_member_of"] is None


def test_b11_metadata_does_not_auto_activate_eligible_complex():
    ref_db = {"A1": "ACGT", "A2": "ACGT"}
    rows = [
        {"accession": "A1", "binomial": "Testus alpha", "genus": "Testus",
         "complex": "Testus_alpha_cpx", "strain": "", "complex_status": "pending"},
        {"accession": "A2", "binomial": "Testus gamma", "genus": "Testus",
         "complex": "Testus_alpha_cpx", "strain": "", "complex_status": "pending"},
    ]
    with pytest.warns(UserWarning, match="eligible to activate"):
        meta = m.build_metadata(ref_db, rows)
    assert meta["A1"]["complex_member_of"] is None
    assert meta["A2"]["complex_member_of"] is None


def test_b11_metadata_typo_value_does_not_grant_pending():
    """A typo'd complex_status must not be silently treated as 'pending' by
    build_metadata either -- the complex stays a normal (non-null) complex
    assignment, exactly as if the column were absent."""
    ref_db = {"A1": "ACGT", "A2": "ACGT"}
    rows = [
        {"accession": "A1", "binomial": "Testus alpha", "genus": "Testus",
         "complex": "Testus_alpha_cpx", "strain": "", "complex_status": "Pending"},
        {"accession": "A2", "binomial": "Testus beta", "genus": "Testus",
         "complex": "Testus_alpha_cpx", "strain": "", "complex_status": "Pending"},
    ]
    meta = m.build_metadata(ref_db, rows)
    assert meta["A1"]["complex_member_of"] == "Testus_alpha_cpx"
    assert meta["A2"]["complex_member_of"] == "Testus_alpha_cpx"


# ═══ B1.2 (roadmap 2.2): Top_Candidates CSV column ══════════════════════

#: D48-E-1: substitution rate of the b12 genus/unknown query (start 0.35, +0.05
#: per step if the query lands on species/complex).
B12_SUBSTITUTION_FRAC = 0.35


def test_b12_csv_has_top_candidates_column_and_consistent_width(built_ref, tmp_path):
    work = tmp_path / "b12_csv"; work.mkdir()
    _copy_ref(built_ref, work)
    import random
    # D48-E-1: a divergent copy of one mini_ref reference (substitutions only,
    # fixed seed), not a random sequence -- under the E3 coverage floor a random
    # query aligns with no reference and the row would be an error row.
    rng = random.Random(20260828)
    src_seq = m.read_fasta(os.path.join(FIXTURES, "mini_ref.fasta"))[0][1]
    query = list(src_seq)
    for i in rng.sample(range(len(query)), round(B12_SUBSTITUTION_FRAC * len(query))):
        query[i] = rng.choice([b for b in "ACGT" if b != query[i]])
    query = "".join(query)
    _, xa, yb, _ = m.best_oriented_alignment(query, src_seq)
    assert m.math.isfinite(m.k2p_with_coverage(query, src_seq, xa, yb)), \
        "test query must stay inside the coverage floor of its source reference"
    (work / "ood_query.fasta").write_text(">ood\n" + query + "\n", encoding="utf-8")
    _run(["identify", "ood_query.fasta", "--ref", "mini_ref.fasta",
          "--output-dir", "res"], cwd=work)
    with open(work / "res" / "ood_query_result.csv", newline="", encoding="utf-8-sig") as f:
        rows = list(csv.reader(f))
    header, data_rows = rows[0], rows[1:]
    # v1.0-rc9-fix: Group_Members is appended after the original 30 columns, so
    # Top_Candidates is now second-to-last; the 30-column order itself is unchanged.
    # D48-N1 / D48-F F-3: Display_Name is appended after Group_Members.
    assert header.index("Group_Members") == 30 and header[-1] == "Display_Name"
    assert header.index("Top_Candidates") == 29
    assert data_rows, "no data rows"
    for r in data_rows:
        assert len(r) == len(header), (len(r), len(header), r)
    level_i = header.index("Primary_Level")
    cand_i = header.index("Top_Candidates")
    r = data_rows[0]
    assert r[level_i] in ("genus", "unknown"), (
        "test query must not accidentally hit species/complex on the mini DB")
    assert r[cand_i], "Top_Candidates must be populated for a genus/unknown call"
    assert ":" in r[cand_i]


def test_b12_csv_top_candidates_empty_on_species_call(built_ref, tmp_path):
    work = tmp_path / "b12_csv_species"; work.mkdir()
    _copy_ref(built_ref, work)
    _run(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta",
          "--output-dir", "res"], cwd=work)
    with open(work / "res" / "mini_query_result.csv", newline="", encoding="utf-8-sig") as f:
        rows = list(csv.reader(f))
    header, data_rows = rows[0], rows[1:]
    level_i = header.index("Primary_Level")
    cand_i = header.index("Top_Candidates")
    id_i = header.index("Primary_ID")
    for r in data_rows:
        if r[id_i] == "ERROR" or r[level_i] in ("species", "complex"):
            assert r[cand_i] == "", (r[level_i], r[cand_i])


# ═══ B2.3 (roadmap 5.1.3): identify top_k/band default consolidated ═════

def test_b23_default_constants_reflect_env_at_import_time():
    """`barcodeid.cli` imports DEFAULT_IDENTIFY_TOP_K/BAND from config.py rather
    than hardcoding 50/64 -- if it ever drifted back to a separate literal,
    this env override would stop being reflected."""
    env = os.environ.copy()
    env["ITS_TOPK"] = "7"
    env["ITS_BAND"] = "33"
    proc = subprocess.run(
        [sys.executable, "-c",
         "from barcodeid.cli import DEFAULT_IDENTIFY_TOP_K, DEFAULT_IDENTIFY_BAND; "
         "print(DEFAULT_IDENTIFY_TOP_K, DEFAULT_IDENTIFY_BAND)"],
        cwd=SRC_DIR, env=env, capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == "7 33"


def test_b23_default_constants_unchanged_when_env_unset():
    env = os.environ.copy()
    env.pop("ITS_TOPK", None)
    env.pop("ITS_BAND", None)
    proc = subprocess.run(
        [sys.executable, "-c",
         "from barcodeid.cli import DEFAULT_IDENTIFY_TOP_K, DEFAULT_IDENTIFY_BAND; "
         "print(DEFAULT_IDENTIFY_TOP_K, DEFAULT_IDENTIFY_BAND)"],
        cwd=SRC_DIR, env=env, capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == "50 64"


def test_b23_identify_and_simple_mode_agree_on_topk_from_env(
        built_default_ref, tmp_path):
    """Behavioral proof, not just import-source: `identify` (no --top-k) and
    simple mode (`python barcodeid_engine.py query.fasta`) must retrieve with the
    SAME top_k when ITS_TOPK is set -- they used to be two independently
    hardcoded 50s that happened to agree by coincidence."""
    work = tmp_path / "b23_shared"; work.mkdir()
    shutil.copytree(built_default_ref / "data", work / "data")
    shutil.copy(built_default_ref / "mini_query.fasta", work / "mini_query.fasta")
    env = {"ITS_TOPK": "1"}  # aggressive: forces a real retrieval-breadth cut
    _run(["identify", "mini_query.fasta", "--output-dir", "res"],
         cwd=work, env_extra=env)
    _run(["mini_query.fasta"], cwd=work, env_extra=env)  # simple mode -> result/
    identify_csv = (work / "res" / "mini_query_result.csv").read_bytes()
    simple_csv = (work / "result" / "mini_query_result.csv").read_bytes()
    assert identify_csv == simple_csv
