"""The web app names the program BarcodeID only, in any spelling, and uses the terms of the article (D84-13).

OLD_NAME_WIDE matches "ITS", then up to six separators (one character that is not a letter or digit, including
U+2010-U+2015, U+2212, U+00AD and NBSP; one HTML tag; or one HTML entity), then "K2P"; case-insensitive and not preceded
by a letter or digit. The possessive form (lower-case "its", one ordinary space, then the distance name) is not a match. This is the one
definition of the pattern: the hygiene scan of the release tree imports it from here.

The app is driven headlessly with streamlit.testing.v1.AppTest on the Identify page; under an engine-only environment
the AppTest test is skipped, never silently passed."""
from __future__ import annotations

import ast
import csv
import random
import re
import subprocess
import sys

import pytest

from golden_cases import REPO_ROOT

OLD_NAME_WIDE = re.compile(r"(?<![0-9A-Za-z])(?!(?-i:its\x20K2P))ITS(?:<[^<>]{1,40}>|&#?\w{1,10};|[^0-9A-Za-z]){0,6}K2P",
                           re.I)
TEXT_ELEMENTS = ("title", "header", "subheader", "markdown", "caption", "info", "warning", "error", "success")


def run_identify_page(monkeypatch, decision_rule: str | None = None):
    """Render the Identify page once; registry.json is restored afterwards (the app re-seeds it on start)."""
    AppTest = pytest.importorskip("streamlit.testing.v1").AppTest
    if decision_rule is None:
        monkeypatch.delenv("ITS_DECISION_RULE", raising=False)
    else:
        monkeypatch.setenv("ITS_DECISION_RULE", decision_rule)
    monkeypatch.setenv("BARCODEID_PUBLIC", "")
    monkeypatch.chdir(REPO_ROOT)
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=300)
        at.run()
        assert not at.exception, at.exception
        return at
    finally:
        if saved is not None:
            registry.write_bytes(saved)


def run_page(monkeypatch, page: str):
    """Render the page chosen in the top bar ("Identify", "Build database", "About")."""
    at = run_identify_page(monkeypatch)
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        at.radio(key="nav").set_value(page).run()
        assert not at.exception, at.exception
        return at
    finally:
        if saved is not None:
            registry.write_bytes(saved)


def filter_counts(at) -> dict:
    """{level name: count} read from the level filter buttons above the results ("All 18", "Genus 0", ...)."""
    return {b.label.rsplit(" ", 1)[0]: int(b.label.rsplit(" ", 1)[1]) for b in at.button
            if str(b.key or "").startswith("flt_")}


def rendered_texts(at) -> list[str]:
    return [str(e.value) for kind in TEXT_ELEMENTS for e in getattr(at, kind)]


def test_old_name_pattern_cases():
    for text in ("ITS\u2011K2P", "ITS\u2011<em>K2P</em>", "ITS\x26nbsp;K2P", "its\x2dk2p", "ITS\x5fK2P", "Its\x20K2P"):
        assert OLD_NAME_WIDE.search(text), text
    for text in ("its\x20K2P distance", "BarcodeID", "ITSx then K2P"):
        assert not OLD_NAME_WIDE.search(text), text


def test_identify_page_shows_no_earlier_program_name(monkeypatch):
    hits = [t for t in rendered_texts(run_identify_page(monkeypatch)) if OLD_NAME_WIDE.search(t)]
    assert hits == []


# ── terms of the article ──────────────────────────────────────────────────────────────────────────────────────────
#: Words the interface does not use. "v1"/"v2" only as a generation label, never inside a version such as v1.0.
NOT_ON_SCREEN = re.compile(r"calibrated probability|radius|\bv[12]\b(?!\.\d)|rc6|hybrid|cascade|demo", re.I)
#: Engine codes shown as they are written in the result (reason codes such as HYBRID_SPECIES_GROUP, the
#: RC6_FALLBACK_ prefix): upper case joined by "_". They are result values, not interface wording.
ENGINE_CODE = re.compile(r"\b[A-Z0-9]+(?:_[A-Z0-9]+)+_?")
#: Markup is not text on screen: the <style> sheet (its comments mention the CSS cascade) and the CSS property
#: border-radius inside style attributes.
MARKUP = re.compile(r"<style>.*?</style>|border-radius", re.S)
DISPLAY_CALLS = {"markdown", "caption", "title", "header", "subheader", "error", "warning", "info", "success",
                 "metric", "button", "radio", "expander", "spinner", "slider", "text_input", "text_area",
                 "file_uploader", "download_button", "checkbox", "multiselect", "segmented_control", "tabs",
                 "selectbox", "number_input", "toggle", "set_page_config", "TextColumn", "ProgressColumn",
                 "NumberColumn", "progress", "toast", "write"}
NOT_TEXT_KEYWORDS = {"key", "type", "mime", "file_name", "format", "unsafe_allow_html", "width", "height",
                     "label_visibility", "selection_mode", "on_select"}


def _strings(node) -> list[str]:
    return [n.value for n in ast.walk(node) if isinstance(n, ast.Constant) and isinstance(n.value, str)]


def display_strings(source: str) -> list[str]:
    """String literals written in app.py that reach the screen: every literal inside a Streamlit display call
    (arguments and keyword arguments other than NOT_TEXT_KEYWORDS, f-string parts included) and every module-level
    constant such a call names."""
    tree = ast.parse(source)
    constants = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    constants[target.id] = _strings(node.value)
    found = []
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr in DISPLAY_CALLS):
            continue
        parts = list(node.args) + [kw.value for kw in node.keywords if kw.arg not in NOT_TEXT_KEYWORDS]
        for part in parts:
            found += _strings(part)
            found += [s for n in ast.walk(part) if isinstance(n, ast.Name) for s in constants.get(n.id, [])]
    return found


def _offending(texts) -> list[str]:
    return [t for t in texts if NOT_ON_SCREEN.search(ENGINE_CODE.sub("", MARKUP.sub("", t)))]


def test_app_source_uses_the_terms_of_the_article():
    """Skipped on purpose: engine codes (ENGINE_CODE: result values shown as written), the log the engine prints
    during a build (engine output, shown as written in the build page's log panel) and markup (MARKUP: the style
    sheet and CSS properties, never shown as text). Checked: every literal that reaches the screen from app.py."""
    texts = display_strings((REPO_ROOT / "app.py").read_text(encoding="utf-8"))
    assert texts and _offending(texts) == []


def test_identify_page_uses_the_terms_of_the_article(monkeypatch):
    assert _offending(rendered_texts(run_identify_page(monkeypatch))) == []


def test_non_default_decision_rule_is_shown_only_when_set(monkeypatch):
    note = "This server uses a non-default decision rule (set by the operator)."
    assert not any(note in t for t in rendered_texts(run_identify_page(monkeypatch)))
    assert any(note in t for t in rendered_texts(run_identify_page(monkeypatch, decision_rule="rc6")))


def test_no_identification_tile_counts_an_unknown_call(monkeypatch):
    # A reference ITS with 25 % of its sites substituted: it still aligns over its whole length (a random sequence
    # fails the coverage check and is reported as an error), but no level is supported, so the call is unknown.
    rng = random.Random(84)
    header, body = (REPO_ROOT / "data" / "ref.fasta").read_text(encoding="utf-8").split(">")[1].split("\n", 1)
    seq = list(body.replace("\n", ""))
    for i in rng.sample(range(len(seq)), int(0.25 * len(seq))):
        seq[i] = rng.choice([b for b in "ACGT" if b != seq[i]])
    seq = "".join(seq)
    AppTest = pytest.importorskip("streamlit.testing.v1").AppTest
    monkeypatch.delenv("ITS_DECISION_RULE", raising=False)
    monkeypatch.setenv("BARCODEID_PUBLIC", "")
    monkeypatch.chdir(REPO_ROOT)
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=300)
        at.run()
        [t for t in at.text_area if t.key == "paste_fasta"][0].set_value(f">mutated_reference\n{seq}\n")
        [b for b in at.button if b.key == "btn_run"][0].click()
        at.run()
        assert not at.exception, at.exception
        tiles = filter_counts(at)
    finally:
        if saved is not None:
            registry.write_bytes(saved)
    assert tiles["All"] == 1 and tiles["No identification"] == 1, tiles
    assert [tiles[k] for k in ("Species", "Species complex", "ITS species group", "Genus")] == [0] * 4


# ── layout ─────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_author_is_named_once(monkeypatch):
    """The author appears once in the whole app: on the About page (no author block anywhere else)."""
    assert sum(t.count("Tran Tuan Khoi") for t in rendered_texts(run_identify_page(monkeypatch))) == 0
    assert sum(t.count("Tran Tuan Khoi") for t in rendered_texts(run_page(monkeypatch, "About"))) == 1
    assert sum(t.count("Tran Tuan Khoi") for t in display_strings((REPO_ROOT / "app.py").read_text(encoding="utf-8"))) == 1


# ── outcomes: no identification versus error (D84-14) ────────────────────────────────────────────────────────────
#: Two queries for which run_query itself returns an error record, which the CLI writes as Primary_Level = unknown.
#: They have to be these sequences: most random sequences still align over the coverage floor and end as
#: ALL_LEVELS_FAILED (a successful unknown call), so they never reach the error path this checks. random_560
#: (random.Random(84), 560 bp) is one that no reference aligns over >= 80 % of; short_12 is shorter than one k-mer
#: of the index, so retrieval finds no candidate at all.
def random_sequence(length: int) -> str:
    rng = random.Random(84)
    return "".join(rng.choice("ACGT") for _ in range(length))


NOT_ITS = {"random_560": random_sequence(560),
           "short_12": "ACGTACGTACGT"}
#: Primary_Reason the CLI writes for them (message, then the QC note).
NOT_ITS_REASON = {"random_560": "No reference aligns over >= 80 % of the shorter sequence (coverage floor); check "
                                "that the query is a fungal ITS1-5.8S-ITS2 sequence",
                  "short_12": "No candidates from k-mer index | QC: Too short: 12 bp (min 80)"}
EXAMPLES = REPO_ROOT.parent / "examples"


def run_fasta(monkeypatch, fasta: str, select_row: int | None = None):
    """Identify `fasta` on the shipped database (default decision rule), then select one row of the results table
    if asked; registry.json is restored afterwards."""
    AppTest = pytest.importorskip("streamlit.testing.v1").AppTest
    monkeypatch.delenv("ITS_DECISION_RULE", raising=False)
    monkeypatch.setenv("BARCODEID_PUBLIC", "")
    monkeypatch.chdir(REPO_ROOT)
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=900)
        at.run()
        [t for t in at.text_area if t.key == "paste_fasta"][0].set_value(fasta)
        [b for b in at.button if b.key == "btn_run"][0].click()
        at.run()
        assert not at.exception, at.exception
        if select_row is not None:
            at.session_state["results_table"] = {"selection": {"rows": [select_row], "columns": []}}
            at.run()
            assert not at.exception, at.exception
        return at
    finally:
        if saved is not None:
            registry.write_bytes(saved)


def _fasta(records: dict) -> str:
    return "".join(f">{k}\n{v}\n" for k, v in records.items())


def test_engine_error_records_are_no_identification(monkeypatch):
    at = run_fasta(monkeypatch, _fasta(NOT_ITS))
    df = at.session_state["results_df"]        # the downloads are built from this frame
    assert list(df["Level"]) == ["unknown", "unknown"]
    assert list(df["Identification"]) == ["—", "—"]
    assert list(df["Reason"]) == [NOT_ITS_REASON[k] for k in NOT_ITS]
    tiles = filter_counts(at)
    assert tiles["All"] == 2 and tiles["No identification"] == 2 and "Error" not in tiles, tiles
    assert set(at.dataframe[0].value["Level"]) == {"No identification"}


def test_too_long_query_is_an_error_not_processed(monkeypatch):
    at = run_fasta(monkeypatch, _fasta({"too_long_1900": random_sequence(1900)}))
    df = at.session_state["results_df"]
    assert list(df["Level"]) == ["error"] and list(df["Identification"]) == ["Not processed"]
    assert list(at.dataframe[0].value["Level"]) == ["Error"]
    assert "too long" in df["Reason"].iloc[0]
    assert filter_counts(at)["Error"] == 1 and filter_counts(at)["No identification"] == 0
    # D84-14 P3: no text on screen is exactly "ERROR" (the build log's "[ERROR] ..." marker is not).
    assert "ERROR" not in rendered_texts(at) + list(at.dataframe[0].value["Identification"])
    assert "ERROR" not in display_strings((REPO_ROOT / "app.py").read_text(encoding="utf-8"))


def test_smoke_queries_match_the_cli_next_to_no_identification(monkeypatch):
    smoke = (EXAMPLES / "smoke_queries.fasta").read_text(encoding="utf-8")
    at = run_fasta(monkeypatch, _fasta(NOT_ITS) + smoke)
    df = at.session_state["results_df"]
    with open(EXAMPLES / "expected" / "smoke_queries_result.csv", encoding="utf-8-sig", newline="") as fh:
        cli = list(csv.DictReader(fh))
    assert len(cli) == 16 and len(df) == 18
    assert list(df["Level"][:2]) == ["unknown", "unknown"]
    app_rows = [(lv, "" if name == "—" else name) for lv, name in zip(df["Level"][2:], df["Identification"][2:])]
    assert app_rows == [(r["Primary_Level"], r["Primary_ID"]) for r in cli]


def test_species_group_panel_uses_the_terms_of_the_article(monkeypatch):
    """The candidates table of an ITS species group, as rendered, is headed with the terms of the article; the
    engine's label value (species_group.label, also in the engine's recommendation text) is a result value and is
    left as written."""
    texts = display_strings((REPO_ROOT / "app.py").read_text(encoding="utf-8"))
    assert not [t for t in texts if "ITS-unresolved" in t or "Curated complex" in t]
    at = run_fasta(monkeypatch, _smoke_record("FJ534878.1"))
    rendered = [m.value for m in at.markdown if not m.value.lstrip().startswith("<style>")]
    assert any("<th>Candidate species</th>" in t and "<th>Species complex</th>" in t for t in rendered)
    assert not [t for t in rendered if "Curated complex" in t]
    assert all('class="eng-note"' in t for t in rendered if "ITS-unresolved" in t)


# ── results layout (D84-14 V3-V5) ─────────────────────────────────────────────────────────────────────────────────
def _smoke_record(accession: str) -> str:
    for block in (EXAMPLES / "smoke_queries.fasta").read_text(encoding="utf-8").split(">")[1:]:
        if block.startswith(accession):
            return ">" + block
    raise AssertionError(f"{accession} not in smoke_queries.fasta")


def test_its_species_group_row_shows_level_name_and_no_score(monkeypatch):
    """FJ534878.1 is called as an ITS species group (Cryptococcus gattii/neoformans/tetragattii) on the shipped
    database. The table shows the level name and no score; the detail panel shows one label, a sentence instead of
    a score, and the technical line inside a closed expander. The values behind the downloads do not change."""
    at = run_fasta(monkeypatch, _smoke_record("FJ534878.1"), select_row=0)
    table, df = at.dataframe[0].value, at.session_state["results_df"]
    assert list(table["Level"]) == ["ITS species group"] and list(df["Level"]) == ["species_group"]
    assert list(table["Confidence score"]) == ["no score"]
    assert df["Confidence"].iloc[0] > 0                       # the engine's heuristic value is still exported
    texts = [m.value for m in at.markdown if not m.value.lstrip().startswith("<style>")]   # not the style sheet
    assert any("No confidence score is given for an ITS species group." in t for t in texts)
    assert not [t for t in texts if "cbar-wrap" in t or "% (heuristic)" in t]
    assert sum(t.count('class="lv lv-group"') for t in texts) == 1        # one label, at the head of the panel
    # the engine's own label stays only inside its recommendation text, which is a result value
    assert all("ITS-unresolved: ITS cannot separate" in t for t in texts if "ITS-unresolved" in t)
    assert any("Candidate species</th>" in t and "Species complex</th>" in t for t in texts)
    [tech] = [e for e in at.expander if e.label == "Technical details"]
    assert tech.proto.expanded is False
    assert any("HYBRID_SPECIES_GROUP" in m.value for m in tech.markdown)


# ── one version number (D84-15) ───────────────────────────────────────────────────────────────────────────────────
#: The internal build number of BarcodeID v1.0, kept only in the records (index meta, calibration report, speed
#: environment); written with an escape so that this file does not itself carry it.
INTERNAL_BUILD = "2\x2e3\x2e0"


def test_app_shows_one_version_number(monkeypatch):
    texts = display_strings((REPO_ROOT / "app.py").read_text(encoding="utf-8"))
    assert not [t for t in texts if INTERNAL_BUILD in t]
    rendered = rendered_texts(run_identify_page(monkeypatch))
    assert not [t for t in rendered if INTERNAL_BUILD in t or "· release" in t]
    assert any("BarcodeID v1.0" in t for t in rendered)


def test_cli_version_is_barcodeid_v1_0():
    proc = subprocess.run([sys.executable, "barcodeid_engine.py", "--version"], cwd=str(REPO_ROOT),
                          capture_output=True, text=True, encoding="utf-8")
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == "BarcodeID v1.0"


def test_identify_gives_no_engine_version_warning(tmp_path):
    """The shipped manifest is stamped with the running version, so identify does not warn that it was written by
    another engine version."""
    record = ">" + (EXAMPLES / "smoke_queries.fasta").read_text(encoding="utf-8").split(">")[1]
    query = tmp_path / "q.fasta"
    query.write_text(record, encoding="utf-8")
    proc = subprocess.run([sys.executable, "-W", "always", "barcodeid_engine.py", "identify", str(query),
                           "--output-dir", str(tmp_path / "out")],
                          cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8")
    assert proc.returncode == 0, proc.stderr
    assert "engine_version" not in proc.stderr + proc.stdout


# ── page shell (D84-17) ───────────────────────────────────────────────────────────────────────────────────────────
NAV = ["Identify", "Build database", "About"]


def test_no_element_is_in_the_sidebar(monkeypatch):
    for page in NAV:
        at = run_page(monkeypatch, page)
        assert not at.sidebar.children, (page, at.sidebar.children)


def test_top_bar_names_the_program_the_pages_and_the_reference(monkeypatch):
    at = run_identify_page(monkeypatch)
    html = " ".join(m.value for m in at.markdown)
    assert '<span class="tb-name">BarcodeID</span>' in html
    assert '<span class="version-pill">v1.0</span>' in html
    nav = at.radio(key="nav")
    assert list(nav.options) == NAV and nav.value == "Identify"
    # counts of the database in use, read here independently from its reporting map
    with open(REPO_ROOT / "data" / "ref_reporting_map.csv", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    n_seq, n_sp = len(rows), len({r["binomial"] for r in rows})
    assert (n_seq, n_sp) == (3330, 739)
    assert ("Reference: <span class=\"tb-db\">BarcodeID reference (built-in)</span>"
            f"<span class=\"tb-counts\"> · {n_seq:,} sequences · {n_sp:,} species</span>") in html


def test_about_page_has_the_outcomes_version_and_licence(monkeypatch):
    texts = rendered_texts(run_page(monkeypatch, "About"))
    html = " ".join(texts)
    for name in ("Species", "Species complex", "ITS species group", "Genus", "No identification"):
        assert f"oc-name\">{name}</span>" in html, name
    assert "BarcodeID v1.0" in html and "Apache License 2.0" in html and "Author: Tran Tuan Khoi" in html


# ── Identify page (D84-17 B) ──────────────────────────────────────────────────────────────────────────────────────
def test_level_filters_count_the_table_and_filter_it(monkeypatch):
    """16 example sequences + random_560 (no identification) + a 1900 bp sequence (error): the filter buttons carry the
    counts of the run, and the ITS species group button leaves only those rows in the table."""
    smoke = (EXAMPLES / "smoke_queries.fasta").read_text(encoding="utf-8")
    fasta = _fasta({"random_560": NOT_ITS["random_560"], "too_long_1900": random_sequence(1900)}) + smoke
    at = run_fasta(monkeypatch, fasta)
    df = at.session_state["results_df"]
    counts = filter_counts(at)
    assert counts["All"] == len(df) == 18
    for level, name in [("species", "Species"), ("complex", "Species complex"), ("species_group", "ITS species group"),
                        ("genus", "Genus"), ("unknown", "No identification"), ("error", "Error")]:
        assert counts[name] == int((df["Level"] == level).sum()), name
    assert counts["Error"] == 1 and counts["No identification"] == 1 and counts["ITS species group"] >= 2
    assert [b for b in at.button if b.key == "flt_genus"][0].disabled            # n = 0: shown, not clickable
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        [b for b in at.button if b.key == "flt_species_group"][0].click().run()
        assert not at.exception, at.exception
    finally:
        if saved is not None:
            registry.write_bytes(saved)
    table = at.dataframe[0].value
    assert list(table["Level"]) == ["ITS species group"] * counts["ITS species group"]


def test_detail_panel_of_an_its_species_group(monkeypatch):
    at = run_fasta(monkeypatch, _smoke_record("FJ534878.1"))       # the first row is shown without a click
    texts = [m.value for m in at.markdown if not m.value.lstrip().startswith("<style>")]
    panel = " ".join(texts)
    assert '<span class="dp-q">FJ534878.1</span>' in panel
    assert "Description: FJ534878.1|Cryptococcus_gattii|" in panel
    assert list(at.dataframe[0].value["Query"]) == ["FJ534878.1"]
    df = at.session_state["results_df"]                          # the files keep the header token as before
    assert df["Query"].iloc[0].startswith("FJ534878.1|Cryptococcus_gattii|")
    assert ("Next step for the laboratory</div><div>Report the listed candidate species. Use the recommended second "
            "locus when the species is needed.</div>") in panel
    assert "<i>Cryptococcus gattii</i> complex" in panel
    # no internal complex suffix in what the app writes (the engine's recommendation text is shown as written)
    assert not [t for t in texts if "cpx" in t and 'class="eng-note"' not in t]


def _panel_query(at) -> str:
    panel = " ".join(m.value for m in at.markdown if not m.value.lstrip().startswith("<style>"))
    found = re.findall(r'<span class="dp-q">([^<]+)</span>', panel)
    return found[0] if found else ""


def test_a_click_on_any_cell_shows_its_row_and_the_check_box_follows(monkeypatch):
    """D84-24 B2: a click on any cell of a row (Streamlit reports the cell) or on the row's check box chooses the row of
    the detail panel; the newer of the two wins, and the check box is then put on that row. A new filter shows the
    first row of the new list. AppTest sets the selection as the browser reports it; real clicks are checked in the
    browser."""
    at = run_fasta(monkeypatch, (EXAMPLES / "smoke_queries.fasta").read_text(encoding="utf-8"))
    queries = list(at.dataframe[0].value["Query"])
    assert len(queries) == 16 and _panel_query(at) == queries[0]                   # the first row before any click
    assert list(at.session_state["results_table"]["selection"]["rows"]) == [0]
    for rows, cells, shown in (([0], [(7, "Identification")], 7),      # a cell of row 8
                               ([7], [(4, "K2P")], 4),                 # a cell of row 5, another column
                               ([2], [(4, "K2P")], 2)):                # then the check box of row 3
        at.session_state["results_table"] = {"selection": {"rows": rows, "columns": [], "cells": cells}}
        at.run()
        assert not at.exception, at.exception
        assert _panel_query(at) == queries[shown], (rows, cells)
        assert list(at.session_state["results_table"]["selection"]["rows"]) == [shown]   # the check box follows
    [b for b in at.button if b.label.startswith("ITS species group")][0].click().run()
    group = list(at.dataframe[0].value["Query"])
    assert len(group) == 5 and _panel_query(at) == group[0]                         # the first row of the new list
    at.session_state["results_table"] = {"selection": {"rows": [0], "columns": [], "cells": [(1, "Identification")]}}
    at.run()
    assert _panel_query(at) == group[1]
    at.session_state["results_table"] = {"selection": {"rows": [0], "columns": [], "cells": [(9, "Identification")]}}
    at.run()                                                         # a row that is not in the filtered table
    assert _panel_query(at) == group[0]


def test_example_sequences_are_loaded_into_the_input(monkeypatch):
    at = run_identify_page(monkeypatch)
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        [b for b in at.button if b.key == "load_examples"][0].click().run()
    finally:
        if saved is not None:
            registry.write_bytes(saved)
    text = at.text_area(key="paste_fasta").value
    assert text == (EXAMPLES / "smoke_queries.fasta").read_text(encoding="utf-8")
    assert text.count(">") == 16


def _identify_page_without_examples() -> None:
    import app as _app  # noqa: PLC0415
    from pathlib import Path as _P  # noqa: PLC0415
    real = _app.EXAMPLES_FASTA
    _app.EXAMPLES_FASTA = _P("no_such_dir") / "smoke_queries.fasta"
    try:
        _app.render_identify()
    finally:
        _app.EXAMPLES_FASTA = real


def test_example_link_is_hidden_without_examples(monkeypatch):
    AppTest = pytest.importorskip("streamlit.testing.v1").AppTest
    monkeypatch.chdir(REPO_ROOT)
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        at = AppTest.from_function(_identify_page_without_examples, default_timeout=120)
        at.run()
        assert not at.exception, at.exception
    finally:
        if saved is not None:
            registry.write_bytes(saved)
    assert [b for b in at.button if b.key == "btn_run"]
    assert not [b for b in at.button if b.key == "load_examples"]


def test_edit_input_returns_the_input_and_new_run_clears_the_results(monkeypatch):
    fasta = _fasta(NOT_ITS)
    at = run_fasta(monkeypatch, fasta)
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        assert "results_df" in at.session_state
        [b for b in at.button if b.key == "edit_input"][0].click().run()
        assert at.text_area(key="paste_fasta").value == fasta
        [b for b in at.button if b.key == "new_run"][0].click().run()
        assert not at.exception, at.exception
    finally:
        if saved is not None:
            registry.write_bytes(saved)
    assert "results_df" not in at.session_state
    assert at.text_area(key="paste_fasta").value == ""


def test_app_loads_nothing_from_the_network():
    """Q25: no web font, no CDN. Neither the app nor its Streamlit config names an outside address."""
    for path in (REPO_ROOT / "app.py", REPO_ROOT / ".streamlit" / "config.toml"):
        text = path.read_text(encoding="utf-8")
        assert "fonts.googleapis" not in text and "http://" not in text and "https://" not in text, path


def test_repeated_short_ids_show_the_full_header(monkeypatch):
    """Two sequences whose headers start with the same id before "|": both rows show their full header, and the
    two rows stay two rows."""
    seq = _smoke_record("FJ534878.1").split("\n", 1)[1]
    at = run_fasta(monkeypatch, f">dup|isolate_a\n{seq}>dup|isolate_b\n{seq}>single|isolate_c\n{seq}")
    assert list(at.dataframe[0].value["Query"]) == ["dup|isolate_a", "dup|isolate_b", "single"]
    assert list(at.session_state["results_df"]["Query"]) == ["dup|isolate_a", "dup|isolate_b", "single|isolate_c"]


def test_build_page_keeps_its_steps_in_the_new_shell(monkeypatch):
    """Part C: same page frame; the two ways to obtain a database stay; no step badge markup is left."""
    at = run_page(monkeypatch, "Build database")
    html = " ".join(m.value for m in at.markdown)
    assert "<h1>Build a reference database</h1>" in html and 'class="step-num"' not in html
    assert "Start from" in html and "Upload a reference FASTA to begin building your database." in html
    assert not at.sidebar.children


# ── display fixes after the first look at the new page (RN-11) ────────────────────────────────────────────────────
def _column_config_widths() -> dict:
    """{column label: width keyword or None} of the results table's column_config in app.py."""
    tree = ast.parse((REPO_ROOT / "app.py").read_text(encoding="utf-8"))
    out = {}
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr in ("TextColumn", "NumberColumn") and node.args
                and isinstance(node.args[0], ast.Constant)):
            w = [kw.value for kw in node.keywords if kw.arg == "width"]
            out[node.args[0].value] = ast.unparse(w[0]) if w else None
    return out


def test_identification_column_takes_the_width_that_remains():
    """D84-22 S3 (replaces the content width of D84-18 U1, which made the table scroll sideways by 8 px): every column
    has a fixed width in pixels; the four short columns keep the width of their content and Identification takes what
    remains in the frame (test_release_runtime.py checks the sum against the frame at 1200 px)."""
    widths = _column_config_widths()
    assert all(w is not None and w.isdigit() for w in widths.values()), widths
    for col in ("Query", "Level", "Confidence score", "K2P"):
        assert int(widths[col]) <= 130, (col, widths)
    assert int(widths["Identification"]) > max(int(widths[c]) for c in ("Query", "Level", "Confidence score", "K2P"))


def test_group_name_breaks_after_slash_and_keeps_its_value(monkeypatch):
    at = run_fasta(monkeypatch, _smoke_record("FJ534878.1"))
    panel = " ".join(m.value for m in at.markdown)
    assert "Cryptococcus gattii/<wbr>neoformans/<wbr>tetragattii" in panel
    assert list(at.session_state["results_df"]["Identification"]) == ["Cryptococcus gattii/neoformans/tetragattii"]
    assert list(at.dataframe[0].value["Identification"]) == ["Cryptococcus gattii/neoformans/tetragattii"]


def test_upload_line_states_the_limit_without_repeating_the_file_types(monkeypatch):
    html = " ".join(m.value for m in run_identify_page(monkeypatch).markdown)
    assert "Up to 2,000 sequences per run · either strand" in html
    assert ".fasta .fas .fa .txt" not in html


# ── navigation across Streamlit releases (RN-12) ──────────────────────────────────────────────────────────────────
def _nav_rules() -> list:
    """(selector, body) of every rule of the app's style sheet that addresses the navigation."""
    sheet = re.search(r"<style>(.*?)</style>", (REPO_ROOT / "app.py").read_text(encoding="utf-8"), re.S).group(1)
    sheet = re.sub(r"/\*.*?\*/", "", sheet, flags=re.S)
    return [(sel.strip(), body) for sel, body in re.findall(r"([^{}]+)\{([^{}]*)\}", sheet) if ".st-key-nav" in sel]


def test_navigation_css_never_hides_an_element_by_its_position():
    """A rule that hid "> div > div:first-child" inside a nav option hid the whole label on Streamlit 1.59 (where the
    text sits one div deeper than on 1.65). No nav rule may hide an element chosen by its position."""
    rules = _nav_rules()
    assert rules
    positional = re.compile(r":first-child|:last-child|:nth-|:first-of-type|>\s*div\s*>\s*div")
    assert not [s for s, body in rules if "display: none" in body.replace("display:none", "display: none")
                and positional.search(s)]
    # the selected option is found whichever way the release marks it
    assert any('[data-selected="true"]' in s and ":has(input:checked)" in s for s, _ in rules)


def test_build_upload_label_does_not_repeat_the_header_format():
    """The sentence above the reference uploader states the header format; the uploader's label is hidden."""
    tree = ast.parse((REPO_ROOT / "app.py").read_text(encoding="utf-8"))
    [call] = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
              and n.func.attr == "file_uploader" and any(k.arg == "key" and getattr(k.value, "value", None) == "ref_up"
                                                         for k in n.keywords)]
    kw = {k.arg: getattr(k.value, "value", None) for k in call.keywords}
    assert kw["label_visibility"] == "collapsed" and "header format" not in call.args[0].value
