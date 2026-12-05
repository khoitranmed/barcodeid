"""B2-B5b (Q2): every artifact written through io_fasta.atomic_write_text / atomic_write_json has LF line ends on
every platform (thresholds, manifest, calibration / quality reports, k-mer optimisation, identify run stats), so
a calibration on Windows reproduces the shipped thresholds byte for byte without a conversion step."""
from __future__ import annotations

import json

from barcodeid.io_fasta import atomic_write_json, atomic_write_text


def test_atomic_write_text_keeps_lf(tmp_path):
    p = tmp_path / "report.txt"
    atomic_write_text(str(p), "line one\nline two\n")
    assert p.read_bytes() == b"line one\nline two\n"


def test_atomic_write_json_keeps_lf(tmp_path):
    p = tmp_path / "thr.json"
    atomic_write_json(str(p), {"a": 1, "b": [1, 2]}, indent=2)
    raw = p.read_bytes()
    assert b"\r\n" not in raw and raw == json.dumps({"a": 1, "b": [1, 2]}, indent=2).encode("utf-8")
