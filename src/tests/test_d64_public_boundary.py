"""D64 (signed 2026-10-05): the public boundary sits at the serialisation layer.

D63-1 step 1 found one surface where the internal curator note (`complex_reporting_note`, map column) reached the
user: CLI `identify --jsonl`, which wrote the run_query() dict verbatim. D64-1: the JSONL record carries the public
`complex_note` (public_note_for -- the CSV Complex_Note / app ComplexNote text) and no internal note; run_query (the
Python API) is unchanged, so the goldens are too. D64-2: every golden query through every surface (CLI CSV, CLI
JSONL, app CSV/JSON download, app detail card) leaks no internal note, no Vietnamese-specific letter and no decision
code. D64-3: a clinical confirmation warning in an internal note is also in the species' public note (English)."""
from __future__ import annotations

import csv
import json
import os
import pickle
import re
import subprocess
import sys

import pytest

from golden_cases import CASES, REPO_ROOT, build_case_queries
from barcodeid.io_fasta import read_fasta

DATA = REPO_ROOT / "data"
#: Vietnamese-specific letters (the D70-2 rule), written as code points: a breve / circumflex, d stroke,
#: o / u horn and the tone marks Vietnamese places on vowels, both cases.
_VI = re.compile("[\u0103\u1eb1\u1eaf\u1eb3\u1eb5\u1eb7\u1ea7\u1ea5\u1ea9\u1eab\u1ead\u0111\u1ec1\u1ebf\u1ec3\u1ec5\u1ec7\u1ed3\u1ed1\u1ed5\u1ed7\u1ed9\u01a1\u1edd\u1edb\u1edf\u1ee1\u1ee3\u01b0\u1eeb\u1ee9\u1eed\u1eef\u1ef1\u1ea1\u1ea3\u1eb9\u1ebb\u1ebd\u1ecb\u1ec9\u0129\u1ecd\u1ecf\u1ee5\u1ee7\u0169\u1ef3\u1ef5\u1ef7\u1ef9"
                 "\u0102\u1eb0\u1eae\u1eb2\u1eb4\u1eb6\u1ea6\u1ea4\u1ea8\u1eaa\u1eac\u0110\u1ec0\u1ebe\u1ec2\u1ec4\u1ec6\u1ed2\u1ed0\u1ed4\u1ed6\u1ed8\u01a0\u1edc\u1eda\u1ede\u1ee0\u1ee2\u01af\u1eea\u1ee8\u1eec\u1eee\u1ef0\u1ea0\u1ea2\u1eb8\u1eba\u1ebc\u1eca\u1ec8\u0128\u1ecc\u1ece\u1ee4\u1ee6\u0168\u1ef2\u1ef4\u1ef6\u1ef8]")
_DCODE = re.compile(r"\bD\d{1,3}[a-z]?\b")

#: Engine text that matches the decision-code pattern but is a locus name: the LSU rDNA D1/D2 domains, recommended
#: as a second marker for an ITS species group ("Consider: LSU D1/D2, BenA, IGS, TEF1a").
_LOCUS_TERMS = ("LSU D1/D2",)


def _map_rows():
    with open(DATA / "ref_reporting_map.csv", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _internal_notes() -> dict:
    """{binomial: internal note} as metadata.build_metadata reads them."""
    out = {}
    for r in _map_rows():
        n = (r.get("complex_reporting_note") or "").strip()
        sp = (r.get("binomial") or "").strip().replace(" ", "_")
        if n and sp:
            out[sp] = n
    return out


def _public_notes() -> dict:
    with open(DATA / "public_notes.csv", encoding="utf-8-sig", newline="") as fh:
        return {r["binomial"].strip(): r["public_note"].strip() for r in csv.DictReader(fh) if r["public_note"].strip()}


INTERNAL = sorted(set(_internal_notes().values()))


def _strings(obj):
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, dict):
        for k, v in obj.items():
            yield str(k)
            yield from _strings(v)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            yield from _strings(v)


def _violations(texts) -> list:
    bad = []
    for text in texts:
        if text in INTERNAL or any(n in text for n in INTERNAL):
            bad.append(("internal_note", text[:80]))
        t = text
        for term in _LOCUS_TERMS:
            t = t.replace(term, "")
        if _VI.search(t):
            bad.append(("vietnamese", text[:80]))
        m = _DCODE.search(t)
        if m:
            bad.append(("decision_code " + m.group(0), text[:80]))
    return bad


# ── the golden queries through the CLI and the app ─────────────────────────
@pytest.fixture(scope="module")
def queries():
    ref = dict(read_fasta(str(DATA / "ref.fasta")))
    return [(c["name"], build_case_queries(ref, c)[1]) for c in CASES]


@pytest.fixture(scope="module")
def cli_run(queries, tmp_path_factory):
    d = tmp_path_factory.mktemp("d64_cli")
    q = d / "golden.fasta"
    q.write_text("".join(f">{n}\n{s}\n" for n, s in queries), encoding="utf-8")
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)
    env["PYTHONPATH"] = str(REPO_ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    proc = subprocess.run([sys.executable, "-m", "barcodeid.cli", "identify", str(q), "--ref", "data/ref.fasta",
                           "--output-dir", str(d / "res"), "--jsonl"],
                          cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8", env=env)
    assert proc.returncode == 0, proc.stderr[-2000:]
    with open(d / "res" / "golden_result.csv", encoding="utf-8-sig", newline="") as fh:
        csv_rows = list(csv.DictReader(fh))
    with open(d / "res" / "golden_result.jsonl", encoding="utf-8") as fh:
        jsonl = [json.loads(line) for line in fh if line.strip()]
    assert len(csv_rows) == len(jsonl) == len(queries)
    return csv_rows, jsonl


@pytest.fixture(scope="module")
def app_df(queries):
    pytest.importorskip("streamlit")
    os.environ.pop("ITS_DECISION_RULE", None)
    import app  # noqa: PLC0415  (side-effect free since D48-E7E8)
    paths = (str(DATA / "ref_k11_index.barcodeid.npz"), str(DATA / "ref_thresholds.json"),
             str(DATA / "ref_reporting_map.csv"))
    df = app._identify(list(queries), *paths, 50, 64)
    assert len(df) == len(queries)
    return df


def test_golden_queries_meet_internal_notes(cli_run):
    """The check below is only meaningful if the golden queries do hit species with an internal note."""
    csv_rows, _ = cli_run
    called = {r["Species_ID"] for r in csv_rows}
    assert len(called & set(_internal_notes())) >= 5
    assert "Talaromyces_marneffei" in called


# ── D64-1: the JSONL record carries the public note, never the internal one ─
def test_d64_1_jsonl_has_no_internal_note_field(cli_run):
    _, jsonl = cli_run
    for rec in jsonl:
        assert "complex_reporting_note" not in rec, rec["sample"]
        assert "complex_reporting_note" not in (rec.get("species") or {}), rec["sample"]
        assert "complex_note" in rec, rec["sample"]


def test_d64_1_jsonl_complex_note_is_the_csv_and_app_note(cli_run, app_df):
    csv_rows, jsonl = cli_run
    app_notes = list(app_df["ComplexNote"])
    for row, rec, app_note in zip(csv_rows, jsonl, app_notes):
        assert rec["sample"] == row["Sample"]
        assert rec["complex_note"] == row["Complex_Note"] == app_note, rec["sample"]
        sg = rec.get("species_group")
        if sg:
            assert sg.get("note") == rec["complex_note"], rec["sample"]
    marneffei = [r for r in jsonl if r["sample"].startswith("talaromyces_marneffei")]
    assert marneffei and all("second marker" in r["complex_note"] for r in marneffei)
    assert any(r.get("species_group") for r in jsonl), "no species_group call among the golden queries"


# ── D64-2: no surface leaks internal text ──────────────────────────────────
def test_d64_2_cli_csv_is_clean(cli_run):
    csv_rows, _ = cli_run
    assert _violations([v for r in csv_rows for v in r.values()]) == []


def test_d64_2_cli_jsonl_is_clean(cli_run):
    _, jsonl = cli_run
    assert _violations(list(_strings(jsonl))) == []


def test_d64_2_app_downloads_are_clean(app_df):
    """The download buttons export (a column subset of) this frame as CSV and JSON."""
    as_csv = list(csv.reader(app_df.to_csv(index=False).splitlines()))
    assert _violations([v for r in as_csv for v in r]) == []
    as_json = json.loads(app_df.to_json(orient="records", indent=2))
    assert _violations(list(_strings(as_json))) == []
    sg_blocks = [json.loads(s) for s in app_df["SpeciesGroup"] if str(s).strip()]
    assert sg_blocks and _violations(list(_strings(sg_blocks))) == []


def _render_cards(df_path: str) -> None:
    import pickle as _p  # noqa: PLC0415
    import app as _app  # noqa: PLC0415
    with open(df_path, "rb") as fh:
        _app._render_results(_p.load(fh))


def test_d64_2_app_detail_cards_are_clean(app_df, tmp_path, monkeypatch):
    AppTest = pytest.importorskip("streamlit.testing.v1").AppTest
    monkeypatch.chdir(REPO_ROOT)
    p = tmp_path / "df.pkl"
    p.write_bytes(pickle.dumps(app_df))
    at = AppTest.from_function(_render_cards, args=(str(p),), default_timeout=120)
    at.run()
    assert not at.exception, at.exception
    import app as _app  # noqa: PLC0415  (the id the detail panel shows for each row)
    labels = set(_app._display_ids(app_df))
    seen, carded = [], set()
    for i in range(len(app_df)):
        at.session_state["results_table"] = {"selection": {"rows": [i], "columns": []}}
        at.run()
        assert not at.exception, at.exception
        texts = [m.value for m in at.markdown] + [c.value for c in at.caption]
        carded |= {lb for lb in labels for t in texts if f'<span class="dp-q">{lb}</span>' in t}
        seen.extend(texts)
    assert carded == labels, f"cards rendered for {len(carded)}/{len(labels)} queries"
    assert any("second marker" in t for t in seen), "the T. marneffei public note is not on its card"
    assert _violations(seen) == []


# ── D64-3: clinical confirmation warnings reach the public note ────────────
_MARKERS = {
    "beta-tubulin": re.compile(r"β-tubulin|beta-tubulin|\bBenA\b|\bBT2\b|\btub2\b", re.I),
    "CaM": re.compile(r"\bCaM\b|calmodulin", re.I),
    "MALDI": re.compile(r"MALDI", re.I),
    "IGS": re.compile(r"\bIGS\d?\b"),
    "confirm": re.compile("confirm|x\u00e1c nh\u1eadn", re.I),
}
#: Keyword hits that describe curation, not a clinical instruction (taxonomy sourcing / complex membership).
_CURATION_WORDING = re.compile(r"NCBI subgenus confirmation|confirmed as additional DB members|not confirmed a member"
                               r"|could not confirm whether|membership not confirmed|not enough source to confirm "
                               r"membership|no confirmed section-level group|confirmed MCC members"
                               r"|no source found confirming or excluding")
#: D64-3 list: species whose internal note tells the user to confirm the call -> markers the public note must name.
CLINICAL_WARNINGS = {
    "Talaromyces_marneffei": ("beta-tubulin", "CaM"),
    "Cryptococcus_neoformans": ("MALDI",),
    "Cryptococcus_deneoformans": ("MALDI",),
    "Phaeoacremonium_parasiticum": ("beta-tubulin",),
    "Phaeoacremonium_rubrigenum": ("beta-tubulin",),
}


def test_d64_3_every_internal_warning_is_classified():
    """A new internal note with a confirmation keyword fails here until it is listed (clinical or curation)."""
    hits = set()
    for sp, note in _internal_notes().items():
        if any(rx.search(_CURATION_WORDING.sub("", note)) for rx in _MARKERS.values()):
            hits.add(sp)
    assert hits == set(CLINICAL_WARNINGS)


@pytest.mark.parametrize("species", sorted(CLINICAL_WARNINGS))
def test_d64_3_public_note_carries_the_warning_in_english(species):
    note = _public_notes().get(species, "")
    assert re.search(r"\bconfirm", note, re.I), (species, note)
    for marker in CLINICAL_WARNINGS[species]:
        assert _MARKERS[marker].search(note), (species, marker)
    assert not _VI.search(note) and not _DCODE.search(note)
