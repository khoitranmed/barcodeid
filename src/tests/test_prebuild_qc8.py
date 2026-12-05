"""QC-8 prebuild audit: atomic-write helper, mapping-column tolerance, and
per-genus threshold fallback for genera absent from thresholds.json.

atomic_write_text/atomic_write_json (barcodeid/io_fasta.py) were added because
every build-path artifact writer in cli.py (quality_report, database_summary,
kmer_optimization, thresholds.json, calibration_report, identify stats.json)
previously wrote directly to the final path with no temp-file+rename step --
a step killed mid-write (Ctrl-C, OOM, power loss) could leave a truncated or
corrupt artifact at that path, silently mistaken for a complete one by the
next pipeline invocation. This is a pure write-mechanism change: same bytes,
same content, only the crash-safety of getting them onto disk differs.
"""
import math
import os
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_DIR = os.path.dirname(TESTS_DIR)
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from barcodeid.io_fasta import atomic_write_text, atomic_write_json
from barcodeid.metadata import read_reporting_map, build_metadata
from barcodeid.evaluate import (
    _tau_out_of_genus, _get_taus_for_key, _evaluate_complex_level,
)


def test_atomic_write_text_produces_expected_content(tmp_path):
    p = tmp_path / "out.txt"
    atomic_write_text(str(p), "hello world\n")
    assert p.read_text(encoding="utf-8") == "hello world\n"


def test_atomic_write_text_no_leftover_tmp_file(tmp_path):
    p = tmp_path / "out.txt"
    atomic_write_text(str(p), "content")
    leftovers = [f for f in os.listdir(tmp_path) if f.endswith(".tmp")]
    assert leftovers == []


def test_atomic_write_text_creates_parent_dirs(tmp_path):
    p = tmp_path / "nested" / "dir" / "out.txt"
    atomic_write_text(str(p), "x")
    assert p.read_text(encoding="utf-8") == "x"


def test_atomic_write_text_overwrites_existing_file_atomically(tmp_path):
    p = tmp_path / "out.txt"
    p.write_text("old content that is much longer than new", encoding="utf-8")
    atomic_write_text(str(p), "new")
    # No partial/mixed content -- either fully old or fully new, and here
    # the call succeeded so it must be fully new.
    assert p.read_text(encoding="utf-8") == "new"


def test_atomic_write_text_never_leaves_a_half_written_file_visible(tmp_path, monkeypatch):
    """Simulate a crash mid-write (exception while writing the temp file):
    the target path must be untouched -- either absent (first write) or
    still holding its prior content (overwrite), never a truncated file."""
    p = tmp_path / "out.txt"
    p.write_text("original", encoding="utf-8")

    import barcodeid.io_fasta as io_fasta_mod

    class BoomIO:
        def write(self, *a, **k):
            raise RuntimeError("simulated crash mid-write")

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

    real_fdopen = os.fdopen

    def fake_fdopen(fd, mode="r", **kwargs):   # kwargs: encoding, newline (LF artifacts, B2-B5b)
        if "w" in mode:
            os.close(fd)
            return BoomIO()
        return real_fdopen(fd, mode, **kwargs)

    monkeypatch.setattr(io_fasta_mod.os, "fdopen", fake_fdopen)
    try:
        io_fasta_mod.atomic_write_text(str(p), "new content")
    except RuntimeError:
        pass
    # Original file must survive untouched -- no truncated/partial write
    # landed at the real path.
    assert p.read_text(encoding="utf-8") == "original"
    # No stray .tmp file left behind either.
    leftovers = [f for f in os.listdir(tmp_path) if f.endswith(".tmp")]
    assert leftovers == []


def test_atomic_write_json_roundtrip(tmp_path):
    import json
    p = tmp_path / "out.json"
    data = {"a": 1, "b": [1, 2, 3], "c": "unicode: café"}
    atomic_write_json(str(p), data, ensure_ascii=False, indent=2)
    assert json.loads(p.read_text(encoding="utf-8")) == data


def test_reporting_map_tolerates_unknown_extra_columns(tmp_path):
    """read_reporting_map must accept a mapping CSV with MORE columns than
    the required {accession, binomial, genus, complex} -- e.g. the new
    D14 complex_reporting_note column, or any future audit column -- since
    the release/ mapping.csv format is a superset of what the engine
    strictly requires."""
    p = tmp_path / "map.csv"
    p.write_text(
        "accession,binomial,genus,complex,strain,complex_reporting_note,"
        "some_future_unknown_column\n"
        "ACC1.1,Genus_species,Genus,,strain1,,unexpected value\n",
        encoding="utf-8",
    )
    rows = read_reporting_map(str(p))
    assert len(rows) == 1
    assert rows[0]["complex_reporting_note"] == ""
    assert rows[0]["some_future_unknown_column"] == "unexpected value"


def test_build_metadata_reads_complex_reporting_note_from_mapping_row():
    """The engine reads complex_reporting_note from the record-level
    reporting map (not release/metadata.csv, which is audit-only and never
    consumed by src/ -- confirmed D13). This is the exact field D14 added
    to release/mapping.csv."""
    rows = [{
        "accession": "ACC1.1", "binomial": "Genus_species", "genus": "Genus",
        "complex": "Genus_species_cpx",
        "complex_reporting_note": "example cross-complex warning",
        "strain": "",
    }, {
        "accession": "ACC2.1", "binomial": "Genus_other", "genus": "Genus",
        "complex": "Genus_species_cpx", "complex_reporting_note": "", "strain": "",
    }]
    ref_db = {"ACC1.1": "ACGT" * 30, "ACC2.1": "ACGT" * 30}
    meta = build_metadata(ref_db, rows)
    assert meta["ACC1.1"]["complex_member_of"] == "Genus_species_cpx"
    assert meta["ACC1.1"]["complex_reporting_note"] == "example cross-complex warning"


def test_tau_out_of_genus_falls_back_to_default_for_unknown_genus():
    """A genus with no genus:<name> block in thresholds.json (true for 191
    of 198 genera in the curated 3090-record DB, since only 7 legacy
    genera have per-genus calibration in the pre-D14 thresholds.json) must
    fall back to thresholds['default'] cleanly, not KeyError/crash."""
    thresholds = {"default": {"tau_out_reject": 0.09}}
    val = _tau_out_of_genus("SomeGenusNeverCalibrated", thresholds)
    assert val == 0.09


def test_tau_out_of_genus_missing_default_uses_hardcoded_fallback():
    val = _tau_out_of_genus("SomeGenusNeverCalibrated", {})
    assert val == 0.08


def _cx_result(species, genus, complex_name, d_min):
    return {
        "species_key": species, "genus": genus, "complex_name": complex_name,
        "d_min": d_min, "d_list": [d_min], "n_reps": 1, "best_sid": f"{species}|ref",
    }


def test_complex_level_blanks_identified_when_uncertain_and_far():
    """F2 (prebuild audit 2026-08-25): reproduces the exact dry-run subset
    case -- querying Aspergillus_costiformis (no complex of its own)
    correctly calls species-level with K2P=0, but the retrieved candidate
    pool also contained a Talaromyces_pinophilus_cpx member at K2P=0.3275
    (a completely unrelated genus, far beyond any meaningful complex
    threshold). Before the fix, _evaluate_complex_level still reported
    identified="Talaromyces_pinophilus_cpx" with status="uncertain" --
    correct on the status field, but misleading in the CSV, which showed a
    specific unrelated complex name next to a confident species call.
    After the fix: identified/k2p are blanked (None/nan) whenever status
    is "uncertain", while status/confidence_score/reason are unchanged --
    this only affects display, not any decision-cascade branch (verified:
    every branch in run_query that reads complex_eval["identified"] first
    gates on status in ("identified","identified_relaxed"), never reached
    when status=="uncertain")."""
    results = [
        _cx_result("Aspergillus_costiformis", "Aspergillus", None, 0.0),
        _cx_result("Talaromyces_pinophilus", "Talaromyces",
                   "Talaromyces_pinophilus_cpx", 0.3275),
    ]
    thresholds = {
        "default": {
            "tau_intraspecies": 0.015, "tau_interspecies": 0.026,
            "tau_species_low": 0.015, "tau_species_high": 0.026,
            "tau_complex": 0.05, "tau_out_reject": 0.08, "tau_ood_reject": 0.08,
        },
    }
    cx = _evaluate_complex_level(results, thresholds, pivot_genus="Aspergillus")
    assert cx["status"] == "uncertain"
    assert cx["identified"] is None
    assert math.isnan(cx["k2p"])
    # The signal that a complex-tagged candidate was seen (just not close
    # enough to trust) survives via status/reason -- only the misleading
    # specific name/distance are gone.
    assert cx["reason"] == "COMPLEX_UNCERTAIN"


def test_complex_level_still_names_identified_when_actually_identified():
    """Guards against the F2 fix overcorrecting: a genuinely close complex
    match must still report its name/distance."""
    results = [
        _cx_result("Talaromyces_pinophilus", "Talaromyces",
                   "Talaromyces_pinophilus_cpx", 0.01),
    ]
    thresholds = {
        "default": {
            "tau_intraspecies": 0.015, "tau_interspecies": 0.026,
            "tau_species_low": 0.015, "tau_species_high": 0.026,
            "tau_complex": 0.05, "tau_out_reject": 0.08, "tau_ood_reject": 0.08,
        },
    }
    cx = _evaluate_complex_level(results, thresholds, pivot_genus="Talaromyces")
    assert cx["status"] == "identified"
    assert cx["identified"] == "Talaromyces_pinophilus_cpx"
    assert cx["k2p"] == 0.01


def test_get_taus_for_key_falls_back_to_default_for_new_genus():
    thresholds = {"default": {
        "tau_intraspecies": 0.015, "tau_interspecies": 0.026,
        "tau_complex": 0.05, "tau_species_low": 0.015,
        "tau_species_high": 0.026,
    }}
    taus = _get_taus_for_key("NeverCalibratedGenus", "species", "X_species", thresholds)
    assert taus["tau_species_low"] == 0.015
    assert taus["tau_species_high"] == 0.026
