"""R1 robustness batch (D48 R1 = D22/D23 audit E9, E11, E12, E15).

Each case pins a defect that failed silently or unsafely; none of them changes a call (goldens byte-identical)."""
from __future__ import annotations

import pickle

import numpy as np
import pytest

from barcodeid import kmer_index as kx

_SEQS = {"A1|Gx_a|S1": "ACGTACGTTGCAACGTTAGCCGATCGATCGGATCCATG",
         "B1|Gx_b|S2": "TTGACCGTAGCATCGATCGGCTAGCTAGGCTAACGTAC"}


def _small_index():
    ki = kx.KmerIndex(k=5)
    ki.build(list(_SEQS.items()))
    return ki


# ── E9: the npz index must load without unpickling ─────────────────────────
def test_e9_saved_index_has_no_object_arrays(tmp_path):
    path = tmp_path / "x.barcodeid.npz"
    kx.save_index(str(path), _small_index(), dict(_SEQS))
    with np.load(path, allow_pickle=False) as z:   # raises on any object array
        assert [str(s) for s in z["ref_ids"]] == list(_SEQS)
        assert [str(s) for s in z["ref_seqs"]] == list(_SEQS.values())
    ki, ref_db = kx.load_index(str(path))
    assert ref_db == _SEQS
    assert ki.query(_SEQS["A1|Gx_a|S1"], top_k=1)[0][0] == "A1|Gx_a|S1"


_RAN: list = []


def _mark(tag):
    """Called only if a pickle inside the npz is executed."""
    _RAN.append(tag)
    return tag


class _Payload:
    def __reduce__(self):
        return (_mark, ("unpickled",))


def test_e9_object_array_index_is_refused_without_running_its_pickle(tmp_path):
    good = tmp_path / "good.barcodeid.npz"
    kx.save_index(str(good), _small_index(), dict(_SEQS))
    with np.load(good, allow_pickle=False) as z:
        arrays = {k: z[k] for k in z.files}
    arrays["ref_ids"] = np.array([_Payload(), "B1|Gx_b|S2"], dtype=object)
    bad = tmp_path / "bad.barcodeid.npz"
    np.savez_compressed(bad, **arrays)
    _RAN.clear()
    with pytest.raises(SystemExit, match="rebuild"):
        kx.load_index(str(bad))
    assert _RAN == [], "load_index unpickled an object array"


# ── E11: the app screens every query (length cap + QC) before aligning it ──
@pytest.fixture(scope="module")
def app_mod():
    pytest.importorskip("streamlit")
    import app  # noqa: PLC0415  (side-effect free since D48-E7E8)
    return app


@pytest.fixture(scope="module")
def shipped(app_mod):
    from golden_cases import REPO_ROOT
    d = REPO_ROOT / "data"
    ref = {}
    with open(d / "ref.fasta", encoding="utf-8") as fh:
        hdr = None
        for line in fh:
            if line.startswith(">"):
                hdr = line[1:].strip()
                ref[hdr] = ""
            else:
                ref[hdr] += line.strip()
    paths = (str(d / "ref_k11_index.barcodeid.npz"), str(d / "ref_thresholds.json"), str(d / "ref_reporting_map.csv"))
    return ref, paths


def test_e11_overlong_query_is_refused_before_alignment(app_mod, shipped, monkeypatch):
    from barcodeid.config import QUERY_MAX_SEQUENCE_LENGTH
    ref, paths = shipped
    seq = next(s for h, s in ref.items() if h.startswith("NR_111348.1|"))
    longq = (seq * (QUERY_MAX_SEQUENCE_LENGTH // len(seq) + 2))[:QUERY_MAX_SEQUENCE_LENGTH + 1]
    seen = []
    real = app_mod.run_query
    monkeypatch.setattr(app_mod, "run_query", lambda qid, *a, **k: seen.append(qid) or real(qid, *a, **k))
    df = app_mod._identify([("long_q", longq), ("ok_q", seq)], *paths, 50, 64)
    assert seen == ["ok_q"], "an over-long query reached the aligner"
    row = df.set_index("Sample").loc["long_q"]
    assert row["Level"] == "error"
    assert f"{QUERY_MAX_SEQUENCE_LENGTH + 1} bp" in row["Reason"] and str(QUERY_MAX_SEQUENCE_LENGTH) in row["Reason"]
    assert df.set_index("Sample").loc["ok_q"]["Level"] == "species"


def test_e11_query_qc_issues_are_shown(app_mod, shipped):
    ref, paths = shipped
    seq = next(s for h, s in ref.items() if h.startswith("NR_111348.1|"))
    df = app_mod._identify([("n_rich", seq + "N" * 120)], *paths, 50, 64)
    row = df.iloc[0]
    assert row["Level"] != "error", "a QC issue must warn, never block"
    assert "QC:" in row["Warnings"] and "N fraction" in row["Warnings"]


# ── E12: concurrent builds capture only their own console output ───────────
def test_e12_concurrent_engine_commands_keep_separate_logs(app_mod):
    """Thread A prints its second line while thread B's capture is active: a process-wide
    redirect sends it into B's log (and B's success marker check could match A's text)."""
    import sys
    import threading
    a_first, b_inside, a_second = threading.Event(), threading.Event(), threading.Event()

    def cmd_a(_):
        print("A-first")
        a_first.set()
        b_inside.wait(5)
        print("A-second BUILD COMPLETE")
        a_second.set()

    def cmd_b(_):
        a_first.wait(5)
        b_inside.set()
        a_second.wait(5)
        print("B-only")

    stdout_before = sys.stdout
    logs = {}
    ta = threading.Thread(target=lambda: logs.__setitem__("a", app_mod._run_engine_cmd(cmd_a, None)))
    tb = threading.Thread(target=lambda: logs.__setitem__("b", app_mod._run_engine_cmd(cmd_b, None)))
    ta.start(); tb.start(); ta.join(10); tb.join(10)
    assert "A-first" in logs["a"] and "A-second BUILD COMPLETE" in logs["a"] and "B-only" not in logs["a"]
    assert logs["b"].strip() == "B-only", logs["b"]
    assert sys.stdout is stdout_before


# ── E15: BOM, QC priority by code, complex without _cpx ────────────────────
_FASTA = ">A1|Gx_alpha|S1 (T)\nACGTACGTTGCA\n>B1|Gx_beta|S2\nTTGACCGTAGCA\n"


@pytest.mark.parametrize("gz", [False, True])
def test_e15_read_fasta_keeps_the_first_record_after_a_bom(tmp_path, gz):
    import gzip
    from barcodeid.io_fasta import read_fasta
    p = tmp_path / ("bom.fasta.gz" if gz else "bom.fasta")
    data = "﻿".encode("utf-8") + _FASTA.encode("utf-8")
    p.write_bytes(gzip.compress(data) if gz else data)
    assert [h for h, _ in read_fasta(str(p))] == ["A1|Gx_alpha|S1 (T)", "B1|Gx_beta|S2"]


def test_e15_length_cap_mismatch_is_a_priority1_failure(tmp_path):
    from barcodeid.config import MAX_SEQUENCE_LENGTH
    from barcodeid.qc import check_ref_quality
    unit = "ACGTTGCAAGCTTCGA"
    long_seq = (unit * (MAX_SEQUENCE_LENGTH // len(unit) + 2))[:MAX_SEQUENCE_LENGTH + 10]
    p = tmp_path / "ref.fasta"
    p.write_text(f">L1|Gx_alpha|S1\n{long_seq}\n", encoding="utf-8")
    passed, res = check_ref_quality(str(p), length_cap_exceptions={"L1": MAX_SEQUENCE_LENGTH + 5})
    assert any("Length cap exception mismatch" in i for i in res["priority1_issues"]), res
    assert not any("Length cap exception mismatch" in i for i in res["priority2_issues"])
    assert passed is False


def test_e15_complex_without_cpx_suffix_is_not_dropped_silently():
    from barcodeid.metadata import build_metadata
    ref_db = {"A1|Gx_alpha|S1": "ACGT", "B1|Gx_beta|S2": "ACGT"}
    rows = [{"accession": "A1", "binomial": "Gx_alpha", "genus": "Gx", "complex": "Gx_alpha_group", "strain": "S1"},
            {"accession": "B1", "binomial": "Gx_beta", "genus": "Gx", "complex": "Gx_alpha_group", "strain": "S2"}]
    with pytest.warns(UserWarning, match="_cpx"):
        build_metadata(ref_db, rows)
