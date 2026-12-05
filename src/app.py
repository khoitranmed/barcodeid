#!/usr/bin/env python3
"""
BarcodeID
Streamlit web interface

Two modes:
  • Identify      — classify query ITS sequences against a reference database
                    (k-mer retrieval → K2P → cascade species → complex →
                    species group → genus → unknown)
  • Build Database — train your OWN reference database
                    (generate-mapping → QC → find-best-k → build-index → calibrate)

Wraps barcodeid_engine only (no fallback to the legacy engine — see invariants).
"""

import streamlit as st
import csv, json, os, sys, math, io, time, contextlib, re, html, uuid, threading, shutil
from types import SimpleNamespace
from pathlib import Path
import pandas as pd

APP_DIR = Path(__file__).parent.resolve()
sys.path.insert(0, str(APP_DIR))

# ── Page config (must be first Streamlit call) ─────────────────────────────
# The window and the tab show "BarcodeID" with the icon of the Windows package (windows/barcodeid.ico, beside src/ in
# the repository, the exported tree and the package); without that file Streamlit's default icon stays.
_PAGE_ICON = APP_DIR.parent / "windows" / "barcodeid.ico"
st.set_page_config(
    page_title="BarcodeID",
    page_icon=str(_PAGE_ICON) if _PAGE_ICON.is_file() else None,
    layout="wide",
    initial_sidebar_state="collapsed",
)

# ── CSS ────────────────────────────────────────────────────────────────────
# D84-17 (Q23, Q25): white, flat, one accent colour; system fonts only, nothing is loaded from the network.
st.markdown("""
<style>

:root {
    --bg:         #FFFFFF;
    --text:       #1B1F24;
    --muted:      #5B6470;   /* 5.9:1 on white */
    --line:       #D5D9DE;
    --line-soft:  #E6E9EC;
    --bg-soft:    #F6F7F8;
    --accent:     #1D4E89;   /* primary button, selected item, link: 8.5:1 on white */
    --row-sel:    #EEF3F9;
    --field-line: #B8BEC6;
    --lv-species: #1B1F24;
    --lv-complex: #1D4E89;
    --lv-group:   #C2620A;   /* dot only */
    --lv-group-text: #8A4504;
    --lv-genus:   #8A93A0;   /* dot only */
    --sans: "Segoe UI", system-ui, -apple-system, "Helvetica Neue", Arial, sans-serif;
    --mono: ui-monospace, "Cascadia Mono", Consolas, monospace;
}

html, body,
[data-testid="stAppViewContainer"],
[data-testid="stMain"] {
    background: var(--bg) !important;
    color: var(--text) !important;
    font-family: var(--sans);
    font-size: 15px;
}
/* Streamlit sets its own family on these two containers, below the ones above. */
[data-testid="stMarkdownContainer"],
[data-testid="stCaptionContainer"] { font-family: var(--sans); }
[data-testid="stMarkdownContainer"] code,
[data-testid="stCaptionContainer"] code { font-family: var(--mono) !important; color: var(--text) !important;
                                          background: var(--bg-soft) !important; }

/* No sidebar (Q23): nothing is written into st.sidebar, and its opener is hidden. */
[data-testid="stSidebar"],
[data-testid="stSidebarCollapsedControl"],
[data-testid="stExpandSidebarButton"],
#MainMenu, footer, [data-testid="stHeader"], [data-testid="stToolbar"], [data-testid="stDecoration"] {
    display: none !important;
}
[data-testid="stMainBlockContainer"] { max-width: 1200px; padding: 0 32px 48px !important; }

h1 { font-family: var(--sans) !important; font-size: 26px !important; font-weight: 600 !important;
     letter-spacing: -0.01em; margin: 0 0 6px !important; padding: 0 !important; color: var(--text) !important; }
.page-sub { color: var(--muted); margin: 0 0 8px; }
.section-label { font-size: 16px; font-weight: 600; color: var(--text); margin: 24px 0 8px; }
.muted { color: var(--muted); }
.muted-sm { color: var(--muted); font-size: 13px; }
.mono { font-family: var(--mono); }
hr { border-color: var(--line) !important; opacity: 1 !important; }
a { color: var(--accent); }

/* ── Tables: Streamlit's floating toolbar (columns, download, search, full screen) is hidden on the read-only tables:
   its download gives another file than the CSV button, and it covers the row of filters. The mapping editor keeps its
   toolbar without the download button; editing does not use the toolbar. ── */
[data-testid="stElementContainer"]:not(.st-key-map_editor) [data-testid="stDataFrame"] > [data-testid="stElementToolbar"] { display: none; }
.st-key-map_editor [data-testid="stElementToolbarButton"]:has(button[aria-label="Download as CSV"]) { display: none; }
/* ── Top bar: brand · navigation · reference ── */
.st-key-topbar { position: relative; margin-bottom: 8px; }
.st-key-topbar::after {                      /* the 1px rule spans the window, not only the column: the box stays as
                                                wide as the column (100vw counted the vertical scrollbar and made the
                                                page scroll sideways); shadow and clip-path paint it out to the window
                                                edges and create no scrollable overflow */
    content: ""; position: absolute; left: 0; bottom: 0; width: 100%; height: 1px; background: var(--line);
    box-shadow: 0 0 0 100vmax var(--line); clip-path: inset(0 -100vmax);
}
.tb-brand { display: flex; align-items: baseline; gap: 8px; white-space: nowrap; padding: 14px 0; }
.tb-name { font-weight: 600; font-size: 19px; letter-spacing: -0.01em; color: var(--text); }
.version-pill { font-family: var(--mono); font-size: 12px; color: var(--muted); }
.tb-ref { font-size: 13px; color: var(--muted); text-align: right; padding: 14px 0;
          white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
.tb-ref .tb-db { color: var(--text); }
.st-key-nav [role="radiogroup"] { gap: 24px !important; flex-wrap: nowrap !important; }
/* Each option is a <label> inside the radio group; its markup differs between Streamlit releases (1.49:
   label[data-baseweb=radio] with the marker first; 1.59: label[data-testid=stRadioOption] with the marker two divs deep;
   1.65: one div deep), so these rules name neither a test id nor a position. */
.st-key-nav [role="radiogroup"] label {
    margin: 0 !important; padding: 15px 0 12px; border-bottom: 3px solid transparent; cursor: pointer;
    background: transparent !important; outline: none !important;
}
/* The round marker: every div of the option that neither is, holds nor sits inside the text container. The input is
   left alone (keyboard focus), and no ancestor of the text is ever hidden. */
.st-key-nav [role="radiogroup"] label div:not([data-testid="stMarkdownContainer"]):not(:has([data-testid="stMarkdownContainer"])):not([data-testid="stMarkdownContainer"] *) {
    display: none !important;
}
.st-key-nav [role="radiogroup"] label p { color: var(--muted); font-size: 15px; white-space: nowrap; }
.st-key-nav [role="radiogroup"] label:is([data-selected="true"], :has(input:checked)) { border-bottom-color: var(--accent); }
.st-key-nav [role="radiogroup"] label:is([data-selected="true"], :has(input:checked)) p { color: var(--text); font-weight: 600; }

/* ── Buttons ── */
.stButton > button, .stDownloadButton > button, [data-testid="stPopover"] button {
    font-family: var(--sans) !important; border-radius: 4px !important; box-shadow: none !important;
}
.stButton > button[kind="primary"] {
    background: var(--accent) !important; border: 1px solid var(--accent) !important;
    color: #FFFFFF !important; font-weight: 600 !important;
}
.stButton > button[kind="primary"]:hover { background: #163D6C !important; border-color: #163D6C !important; }
.stButton > button[kind="secondary"], .stDownloadButton > button {
    background: #FFFFFF !important; color: var(--text) !important; border: 1px solid var(--field-line) !important;
}
.stButton > button[kind="secondary"]:hover, .stDownloadButton > button:hover {
    border-color: var(--accent) !important; color: var(--accent) !important;
}
.stButton > button[kind="tertiary"], [data-testid="stPopover"] button[kind="tertiary"] { color: var(--accent) !important; }
.stButton > button:disabled { color: var(--muted) !important; border-color: var(--line) !important;
                              background: #FFFFFF !important; }
.stButton > button:focus-visible, .stDownloadButton > button:focus-visible,
.stTextArea textarea:focus-visible, .stTextInput input:focus-visible,
[data-testid="stPopover"] button:focus-visible,
.st-key-nav [role="radiogroup"] label:has(input:focus-visible) {
    outline: 2px solid var(--accent) !important; outline-offset: 2px !important;
}

/* ── Inputs ── */
.stTextArea textarea, .stTextInput input { background: #FFFFFF !important; color: var(--text) !important; }
.stTextArea textarea { font-family: var(--mono) !important; font-size: 13px !important; }
[data-baseweb="input"], [data-baseweb="textarea"], [data-baseweb="base-input"] { border-radius: 4px !important; }
[data-testid="stFileUploaderDropzone"] { background: #FFFFFF !important; border: 1px dashed var(--field-line) !important;
                                         border-radius: 4px !important; }

/* ── Containers, expanders, popovers: flat ── */
[data-testid="stExpander"] details { border: 1px solid var(--line) !important; border-radius: 4px !important; }
[data-testid="stExpander"] summary { font-family: var(--sans) !important; color: var(--text) !important; }
[data-testid="stPopoverBody"] { box-shadow: none !important; border: 1px solid var(--line) !important; border-radius: 4px !important; }

/* ── Levels: a dot and the name (no pill) ── */
.lv { white-space: nowrap; }
.lv::before { content: ""; display: inline-block; width: 9px; height: 9px; border-radius: 50%;
              margin-right: 8px; vertical-align: 1px; background: var(--dot, var(--text)); }
.lv-species { --dot: var(--lv-species); }
.lv-complex { --dot: var(--lv-complex); }
.lv-group   { --dot: var(--lv-group); color: var(--lv-group-text); }
.lv-genus   { --dot: var(--lv-genus); }
.lv-unknown::before { width: 7px; height: 7px; background: transparent; border: 1.5px solid var(--muted); }
.lv-error { color: var(--muted); }
.lv-error::before { display: none; }

/* "What BarcodeID reports" (Identify start screen and About page) */
.outcomes { border: 1px solid var(--line); border-radius: 4px; }
.outcomes .oc-head { padding: 12px 16px; border-bottom: 1px solid var(--line); font-weight: 600; }
.outcomes .oc-row { padding: 10px 16px; border-bottom: 1px solid var(--line-soft); }
.outcomes .oc-row:last-child { border-bottom: none; }
.outcomes .oc-name { font-weight: 500; }
.outcomes .oc-text { font-size: 14px; color: var(--muted); padding-left: 17px; }

/* ── Technical details: nearest species / complex / genus ── */
.detail-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(140px, 1fr)); gap: 8px; margin-top: 8px; }
.detail-cell { border: 1px solid var(--line); border-radius: 4px; padding: 8px 12px; }
.detail-cell .dc-label { font-size: 13px; color: var(--muted); margin-bottom: 2px; }
.detail-cell .dc-val { font-family: var(--mono); font-size: 13px; color: var(--text); }

.status-ok   { color: var(--text); font-size: 14px; }
.status-err  { color: #9B1C1C; font-size: 14px; }
.status-warn { color: var(--lv-group-text); font-size: 14px; }

/* ── Build database ── */
.step-head { font-size: 16px; font-weight: 600; color: var(--text); margin: 4px 0 2px; }
.console {
    background: var(--bg-soft); border: 1px solid var(--line); border-radius: 4px; padding: 12px 14px;
    font-family: var(--mono); font-size: 13px; color: var(--text); white-space: pre-wrap; max-height: 320px; overflow: auto;
}
[data-testid="stButtonGroup"] button { font-family: var(--sans) !important; border-radius: 4px !important; }

/* ── Identify: run strip, results, detail panel ── */
.st-key-runstrip { background: var(--bg-soft); border: 1px solid var(--line); border-radius: 4px;
                   padding: 8px 16px; margin: 16px 0 12px; }
.rs-title { font-weight: 600; }
.st-key-detail_panel .dp-head { font-size: 13px; color: var(--muted); }
.dp-q, .dp-ref { font-family: var(--mono); }
.dp-name { font-size: 21px; font-weight: 600; line-height: 1.25; margin: 4px 0 10px;
            word-break: normal !important; overflow-wrap: normal !important; hyphens: none; }
table.cand { width: 100%; font-size: 14px; border-collapse: collapse; margin: 4px 0 12px; }
table.cand th, table.cand td { border: none !important; background: transparent !important; }
table.cand th { text-align: left; color: var(--muted); font-size: 13px; font-weight: 500; padding: 6px 8px 6px 0;
                border-bottom: 1px solid var(--line) !important; }
table.cand td { padding: 8px 8px 8px 0; border-bottom: 1px solid var(--line-soft) !important; }
table.cand .num { text-align: right; font-family: var(--mono); font-size: 13px; }
.next-step { padding: 12px 14px; background: var(--bg-soft); border-radius: 4px; margin: 4px 0 12px; }
.next-step .ns-title { font-weight: 600; margin-bottom: 4px; }
.notes-title { font-weight: 600; margin: 12px 0 4px; }
.st-key-level_filters button { min-height: 34px; }
.st-key-recent_runs .stButton > button { justify-content: space-between; border: none !important;
    border-top: 1px solid var(--line) !important; border-radius: 0 !important; background: #FFFFFF !important; }

@media (max-width: 900px) {
    [data-testid="stHorizontalBlock"]:has(.st-key-detail_panel),
    [data-testid="stHorizontalBlock"]:has(.outcomes) { flex-direction: column !important; }
    [data-testid="stHorizontalBlock"]:has(.st-key-detail_panel) > [data-testid="stColumn"],
    [data-testid="stHorizontalBlock"]:has(.outcomes) > [data-testid="stColumn"] {
        width: 100% !important; flex: 1 1 100% !important; min-width: 100% !important;
    }
    .tb-ref .tb-counts { display: none; }
}

@media (prefers-reduced-motion: reduce) {
    *, *::before, *::after { transition: none !important; animation: none !important; }
}
</style>
""", unsafe_allow_html=True)

# ── Engine import (v2 only — fail loud, never fall back) ───────────────────
# There is deliberately NO `except ImportError: import barcodeid` fallback here.
# v1 defines every name bound below with identical signatures, so falling back
# does not crash — it runs a complete identification while silently changing the
# science: v1 aligns with a linear gap=-2 (the setting that collapses
# C. metapsilosis vs C. orthopsilosis to K2P~0), rejects genera at 0.10 instead
# of 0.12, and has no orientation probe, no isotonic calibration and no abstain
# gate. It also emits no `barcoding` key and no `calibrated_confidence`, both of
# which _identify() reads with defaults — so the results table still fills in and
# still looks trustworthy. A partial update (an old copy overwritten file by file
# instead of replaced as a whole) is exactly the situation that leaves a stale
# barcodeid.py importable, so refusing to start is the only safe behaviour for a
# clinical tool. `.dockerignore` also keeps v1 out of the image.
try:
    import barcodeid_engine as ENGINE
except ImportError as _e:                     # pragma: no cover - startup guard
    raise ImportError(
        "BarcodeID cannot start: barcodeid_engine.py could not be imported "
        f"({_e}). This is the only supported engine — the app will NOT fall "
        "back to the legacy barcodeid.py, because the legacy engine produces different K2P "
        "distances without reporting any error. Place barcodeid_engine.py next to "
        "app.py and restart."
    ) from _e

ENGINE_LABEL = f"v{getattr(ENGINE, 'VERSION', '2.0')}"
#: Release of the shipped engine + database (D68-1): read from barcodeid.RELEASE through the
#: engine shim, never a literal here, so the header always names the release that is running.
RELEASE_LABEL = ENGINE.RELEASE
LEVEL_SPECIES_GROUP = getattr(ENGINE, "LEVEL_SPECIES_GROUP", "species_group")


def _non_default_decision_rule() -> bool:
    """True when the operator set a decision rule other than the default (ITS_DECISION_RULE).
    Read at render time via the engine, so the page never hides the rule the engine is running."""
    rule_fn = getattr(ENGINE, "decision_rule", None)
    return bool(rule_fn) and rule_fn() != getattr(ENGINE, "DECISION_RULE_HYBRID", "hybrid")


HEADER_LABEL = f"BarcodeID {RELEASE_LABEL}"          # D84-15: one version number for users
NAV_PAGES = ["Identify", "Build database", "About"]   # D84-17: the top bar, one row
#: The 16 example sequences, where the installation carries examples/ (not in the image or the web bundle).
EXAMPLES_FASTA = APP_DIR.parent / "examples" / "smoke_queries.fasta"
_BAND = 64   # fixed: full-matrix aligner needs no band (kept for the engine API)
KEEP_STATE = ("db_sel", "search_preset", "topk_override", "topk_manual", "flt_q")   # survive a page change
NON_DEFAULT_RULE_NOTE = "⚠ This server uses a non-default decision rule (set by the operator)."
HAS_TRAINING = all(hasattr(ENGINE, n) for n in (
    "cmd_generate_mapping", "cmd_build_database", "cmd_find_best_k",
    "cmd_build_index", "cmd_calibrate", "resolve_ref_files",
))

read_queries_generic = ENGINE.read_queries_generic
build_metadata       = ENGINE.build_metadata
read_reporting_map   = ENGINE.read_reporting_map
run_query            = ENGINE.run_query
_sanitize_tau_out    = ENGINE._sanitize_tau_out
normalize_sample_id  = ENGINE.normalize_sample_id

# Every index this app builds must use the engine's k-mer document-frequency
# setting. Never re-state the number here: app.py used to pass stop=0.02 at both
# build sites, so fixing the engine default alone left every database built
# through the UI silently crippled (unretrievable references + species calls
# measured against hidden competitors). The getattr default is now unreachable
# (v2 always defines the constant) and is kept only as a belt-and-braces guard.
_STOPWORD_DF_FRAC = getattr(ENGINE, "DEFAULT_STOPWORD_DF_FRAC", 1.0)

from db_registry import Registry, compute_db_id, sha256_hex, BUILTIN_ID
from barcodeid.io_fasta import (ManifestError, _sha256_file, manifest_path_for,
                              read_manifest, verify_manifest,
                              REPORTING_NAMES_MANIFEST_KEY, NO_REPORTING_NAMES_WARNING,
                              reporting_names_path_for, read_reporting_names)
from barcodeid.evaluate import display_name_for
from barcodeid.qc import check_sequence_quality
from barcodeid.config import QUERY_MAX_SEQUENCE_LENGTH
import db_bundle
import db_maintenance
import db_results

# ── Default paths (built-in shipped database) ──────────────────────────────
# B0.1: resolved through the manifest chain (data/ref.fasta + data/ref_manifest.json)
# instead of pointing at index/kmer_index.pkl.gz directly. That file is a
# stale pre-D18 index (still carries the since-removed NR_155948.1) that
# predates the canonical data/ref_k11_index.barcodeid.npz and is never
# manifest-verified -- hardcoding it here silently served stale results.
# resolve_ref_files() picks the newest-built index next to ref.fasta by
# mtime, same resolution the CLI's --ref path uses.
_default_ref_files = ENGINE.resolve_ref_files(str(APP_DIR / "data" / "ref.fasta"))
DEFAULT_INDEX      = _default_ref_files["index"]
DEFAULT_THRESHOLDS = _default_ref_files["thresholds"]
DEFAULT_MAP        = _default_ref_files["reporting_map"]

# Where built and imported databases, run results and the registry are written. BARCODEID_WORKSPACE moves it out of
# the program folder (the Windows package sets it to %LOCALAPPDATA%\BarcodeID\workspace); unset or blank: as before.
_WORKSPACE_ENV = os.environ.get("BARCODEID_WORKSPACE", "").strip()
WORKSPACE   = Path(_WORKSPACE_ENV) if _WORKSPACE_ENV else APP_DIR / "workspace"   # where trained databases are built

# Public/demo deployment flag. Set BARCODEID_PUBLIC=1 on the hosted instance to show
# a data-handling notice at each upload. Build Database stays available (hosted
# instance), but users are told sequences are processed server-side. BarcodeID installed
# or run on the user's own computer leaves this unset, so no notice appears there.
PUBLIC_MODE = os.getenv("BARCODEID_PUBLIC", "").strip().lower() in ("1", "true", "yes", "on")

# ── Database registry (content-addressed store) ──
REGISTRY_PATH = WORKSPACE / "registry.json"

def _owner() -> str:
    """Identity that owns built databases. Local bundle → a single persistent
    'local' library (survives refresh). Hosted demo → a per-session id so users
    never see each other's databases (cross-session reuse is via the download
    bundle, planned T2)."""
    if not PUBLIC_MODE:
        return "local"
    oid = st.session_state.get("_owner_id")
    if not oid:
        oid = "session:" + uuid.uuid4().hex[:12]
        st.session_state["_owner_id"] = oid
    return oid

_BUILTIN_PATHS = {"index": DEFAULT_INDEX, "thresholds": DEFAULT_THRESHOLDS,
                  "reporting_map": DEFAULT_MAP}

@st.cache_resource(show_spinner=False)
def _registry() -> Registry:
    """Shared registry handle; seeds the protected built-in entry once."""
    WORKSPACE.mkdir(parents=True, exist_ok=True)
    reg = Registry(REGISTRY_PATH)
    reg.ensure_builtin(_BUILTIN_PATHS)
    return reg

def _list_databases(reg: Registry, owner: str):
    """List selectable databases, guaranteeing the built-in is always present.

    `_registry()` is cached per process, so its one-off `ensure_builtin` does not
    run again if registry.json later disappears or is replaced (manual cleanup, a
    fresh volume, a corrupt file that `_load` quarantines). That left the selector
    with zero options and crashed the page on `dbs[0]`. Re-seed instead of
    trusting the earlier call."""
    dbs = reg.list(owner)
    if not any(db_id == BUILTIN_ID for db_id, _ in dbs):
        WORKSPACE.mkdir(parents=True, exist_ok=True)
        reg.ensure_builtin(_BUILTIN_PATHS)
        dbs = reg.list(owner)
    return dbs

# ── §4 Resource guards: build concurrency, workspace GC, per-owner quota ─────
BUILD_MAX_CONCURRENCY = int(os.getenv("BARCODEID_BUILD_CONCURRENCY", "2"))
BUILD_WAIT_SECONDS    = float(os.getenv("BARCODEID_BUILD_WAIT_SECONDS", "120"))
WORKSPACE_TTL_HOURS   = float(os.getenv("BARCODEID_WORKSPACE_TTL_HOURS", "48"))
OWNER_QUOTA_MB        = float(os.getenv("BARCODEID_OWNER_QUOTA_MB", "500"))
MAX_QUERY_SEQS        = int(os.getenv("BARCODEID_MAX_QUERY_SEQS", "2000"))
# Bound the in-memory database cache (~6 MB per database — see load_resources).
DB_CACHE_ENTRIES      = int(os.getenv("BARCODEID_DB_CACHE_ENTRIES", "4"))
DB_CACHE_TTL_S        = float(os.getenv("BARCODEID_DB_CACHE_TTL_S", "3600"))
# How often the workspace sweep may re-run on a long-lived process.
GC_INTERVAL_S         = float(os.getenv("BARCODEID_GC_INTERVAL_S", "3600"))

# ── Search-effort presets ───────────────────────────────────────────────────
# Retrieval depth (top_k) expressed as intent rather than a raw number: how many
# reference sequences the k-mer index returns before K2P scoring. Deeper search
# costs time but is less likely to miss a distant true match.
SEARCH_PRESETS = {
    "fast": {"label": "Fast screen", "top_k": 20,
             "blurb": "Quickest. Fine when your sequences are close to the reference set."},
    "balanced": {"label": "Balanced", "top_k": 50,
                 "blurb": "Default. Good accuracy at a sensible speed."},
    "thorough": {"label": "Thorough", "top_k": 100,
                 "blurb": "Widest search. Use for divergent or hard-to-place sequences."},
}
SEARCH_PRESET_DEFAULT = "balanced"
SEARCH_PRESET_DEFAULT_INDEX = list(SEARCH_PRESETS).index(SEARCH_PRESET_DEFAULT)

# Result permalinks (BLAST's RID model): a saved run is retrievable by URL.
RESULTS_DIR    = WORKSPACE / "results"
RESULT_TTL_H   = float(os.getenv("BARCODEID_RESULT_TTL_HOURS", "72"))
RECENT_MAX     = 10

@st.cache_resource(show_spinner=False)
def _build_semaphore() -> threading.BoundedSemaphore:
    """Caps concurrent builds per process. Calibration is CPU-heavy and runs
    synchronously in the Streamlit worker, so N simultaneous builds would starve
    every other session. Sessions are threads in one process, so a bounded
    semaphore is the right scope."""
    return threading.BoundedSemaphore(max(1, BUILD_MAX_CONCURRENCY))

@contextlib.contextmanager
def _build_slot(timeout: float = None):
    """Acquire a build slot, queueing (with a visible spinner) when all slots are
    busy. Yields True if the slot was granted, False on timeout — callers must
    check and skip the work."""
    sem = _build_semaphore()
    wait = BUILD_WAIT_SECONDS if timeout is None else timeout
    if sem.acquire(blocking=False):
        try:
            yield True
        finally:
            sem.release()
        return
    with st.spinner("Another build is running — waiting for a free slot…"):
        granted = sem.acquire(timeout=wait)
    if not granted:
        yield False
        return
    try:
        yield True
    finally:
        sem.release()

def _owner_usage_bytes(reg: Registry, owner: str) -> int:
    return db_maintenance.owner_usage_bytes(WORKSPACE, reg.all(), owner)

@st.cache_resource(show_spinner=False, ttl=GC_INTERVAL_S)
def _gc_periodic() -> int:
    """Sweep stale, unreferenced build dirs.

    The ttl is what makes this run more than once. Cached without one, the sweep
    fired only at process start — on a 24/7 server that never restarts, the
    workspace would then grow forever. Expiring the cache entry every
    GC_INTERVAL_S lets the next page interaction re-run the sweep.
    """
    n = 0
    try:
        n = len(db_maintenance.gc_workspace(
            WORKSPACE, set(_registry().all().keys()), WORKSPACE_TTL_HOURS))
    except Exception:
        pass
    try:
        # Saved runs expire too, or permalinks would accumulate forever.
        n += len(db_results.gc_results(RESULTS_DIR, RESULT_TTL_H))
    except Exception:
        pass
    return n

# ── Resource loading (cached) ──────────────────────────────────────────────
#: {reporting_map_path: {binomial: public_note}} filled by load_resources (T3b).
_PUBLIC_NOTES_CACHE: dict = {}


@st.cache_resource(show_spinner=False, max_entries=DB_CACHE_ENTRIES, ttl=DB_CACHE_TTL_S)
def load_resources(index_path: str, thresholds_path: str, reporting_map_path: str,
                   manifest_sha: str):
    """Load a database into memory. `manifest_sha` (sha256 of the DB manifest)
    is part of the cache key, so a rebuilt or recalibrated DB -- which rewrites
    its manifest -- gets a new entry (D48-E8). It replaces `_sig` (file mtime):
    st.cache_resource does not hash underscore-prefixed parameters, so `_sig`
    never busted the cache. Call through `load_verified_resources`, which checks
    the manifest first.

    Bounded on purpose. Each cached database holds a k-mer index + reference
    sequences — measured at ~7.4 MB for the 288-reference built-in set, roughly
    28x its compressed on-disk size. Every distinct database a user builds or
    imports adds another entry, so an unbounded cache grows without limit on a
    long-lived server (~1.5 GB at 200 databases). `max_entries` evicts
    least-recently-used databases and `ttl` releases idle ones; a re-load costs
    well under a second.

    cache_resource (not cache_data) is deliberate: the index is a live object that
    is expensive to construct and only ever read, so it is shared across sessions
    without copying. cache_data would pickle ~6 MB on every access and hand each
    session its own copy — strictly worse here.

    B0.1: delegates to barcodeid.kmer_index.load_index, the same format-aware
    (magic-byte dispatch) loader cli.py uses, instead of a raw gzip+pickle
    open. The built-in default now resolves to the canonical
    data/ref_k11_index.barcodeid.npz (a zip container, not gzip) -- the old
    gzip.open() here raised BadGzipFile on that format outright. A trained
    (Build Database tab) index can still be either format; load_index
    handles both.
    """
    ki, ref_db = ENGINE.load_index(index_path)
    rows   = read_reporting_map(reporting_map_path)
    # T3b: public note layer next to the data files (blank when absent).
    _pn = ENGINE.read_public_notes(
        os.path.join(os.path.dirname(reporting_map_path) or ".", "public_notes.csv"))
    _PUBLIC_NOTES_CACHE[reporting_map_path] = _pn
    meta   = build_metadata(ref_db, rows)
    with open(thresholds_path, "r", encoding="utf-8") as _ft:
        thr = json.load(_ft)
    thr    = _sanitize_tau_out(thr)
    return ki, ref_db, meta, thr, rows

class DatabaseVerificationError(RuntimeError):
    """The selected database fails its manifest check; Identify must not run."""


_MAP_SUFFIX = "_reporting_map.csv"


def verify_database(index_path: str, thresholds_path: str, reporting_map_path: str) -> str:
    """Check a database against its manifest before it is loaded (D48-E7, C2).

    The registry stores index / thresholds / reporting_map paths only, so the
    reference FASTA and the manifest are derived from `<base>_reporting_map.csv`
    (the resolve_ref_files convention): `<base>.fasta`, `<base>_manifest.json`.
    A derived file that does not exist, an unreadable manifest, a missing entry
    or a hash mismatch raises DatabaseVerificationError -- there is no
    warn-only path. Returns the manifest sha256 (the load_resources cache key).
    """
    if not reporting_map_path.endswith(_MAP_SUFFIX):
        raise DatabaseVerificationError(
            f"reporting map {os.path.basename(reporting_map_path)} does not follow "
            f"<base>{_MAP_SUFFIX}; cannot locate the reference FASTA and manifest")
    ref_fasta = reporting_map_path[: -len(_MAP_SUFFIX)] + ".fasta"
    man_path = manifest_path_for(ref_fasta)
    for path in (ref_fasta, man_path):
        if not os.path.exists(path):
            raise DatabaseVerificationError(f"required file not found: {path}")
    try:
        manifest = read_manifest(ref_fasta)
    except ManifestError as e:
        raise DatabaseVerificationError(str(e)) from e
    files = ENGINE.resolve_ref_files(ref_fasta)
    to_verify = {"ref_fasta": ref_fasta, "reporting_map": reporting_map_path,
                 files["thresholds_manifest_key"]: thresholds_path, "index": index_path}
    if REPORTING_NAMES_MANIFEST_KEY in manifest:          # D48-N1: declared -> verified
        to_verify[REPORTING_NAMES_MANIFEST_KEY] = reporting_names_path_for(ref_fasta)
    problems = verify_manifest(manifest, to_verify)
    if problems:
        raise DatabaseVerificationError("manifest verification failed: " + "; ".join(problems))
    return _sha256_file(man_path)


def reporting_names_for(reporting_map_path: str):
    """D48-N1 names table of a verified database, or None when its manifest does
    not declare one (the caller then shows NO_REPORTING_NAMES_WARNING once per run)."""
    ref_fasta = reporting_map_path[: -len(_MAP_SUFFIX)] + ".fasta"
    manifest = read_manifest(ref_fasta) or {}
    if REPORTING_NAMES_MANIFEST_KEY not in manifest:
        return None
    return read_reporting_names(reporting_names_path_for(ref_fasta))


def load_verified_resources(index_path: str, thresholds_path: str, reporting_map_path: str):
    """verify_database on every call (a cached DB can be tampered with later),
    then the cached load keyed by the manifest sha."""
    sha = verify_database(index_path, thresholds_path, reporting_map_path)
    return load_resources(index_path, thresholds_path, reporting_map_path, sha)


# ── Helpers ────────────────────────────────────────────────────────────────
def _fmt_k2p(v):
    try:
        return f"{v:.4f}" if math.isfinite(v) else "—"
    except Exception:
        return "—"

def _esc(v) -> str:
    """HTML-escape a value before it is interpolated into an unsafe_allow_html
    string. Reference names, sample IDs, reasons and recommendations can all
    originate from a user-supplied FASTA / trained database, so they are
    untrusted at render time — escaping prevents stored/reflected XSS."""
    return html.escape(str(v), quote=True)

#: Display names of the call levels (the values themselves stay as the engine writes them).
LEVEL_LABELS = {"species": "Species", "complex": "Species complex", "species_group": "ITS species group",
                "genus": "Genus", "unknown": "No identification", "error": "Error"}


def _species_group_members(out, ref_db, meta):
    """[{species, k2p, complex}] for a species_group call: K2P is the minimum over the
    member's reference records (the engine reports members and min_k2p_members but not
    the per-member distance), complex from the record-level reporting map."""
    sg = out.get("species_group") or {}
    members = sg.get("members") or []
    if not members:
        return []
    qseq = out.get("_query_seq")
    by_species = {}
    for sid, m in meta.items():
        sp = m.get("species")
        if sp in members:
            by_species.setdefault(sp, []).append(sid)
    rows = []
    for sp in members:
        best, cx = float("nan"), None
        for sid in by_species.get(sp, []):
            cx = cx or meta[sid].get("complex_member_of")
            if qseq and sid in ref_db:
                try:
                    _, xa, yb, _ = ENGINE.best_oriented_alignment(qseq, ref_db[sid])
                    d = ENGINE.k2p_with_coverage(qseq, ref_db[sid], xa, yb)
                    if math.isfinite(d) and not (math.isfinite(best) and best <= d):
                        best = d
                except Exception:
                    pass
        rows.append({"species": sp, "k2p": best, "complex": cx or ""})
    return rows

class _ThreadRoutedStream:
    """D23-E12: sys.stdout / sys.stderr proxy. A write goes to the capture buffer of the
    thread that writes (one Streamlit session per thread), else to the original stream.
    contextlib.redirect_stdout swaps sys.stdout for the whole process, so two concurrent
    builds mixed their logs and the "BUILD COMPLETE" check could match another build."""

    def __init__(self, base):
        self._base = base

    def write(self, s):
        buf = getattr(_CAPTURE, "buf", None)
        return (buf if buf is not None else self._base).write(s)

    def flush(self):
        buf = getattr(_CAPTURE, "buf", None)
        (buf if buf is not None else self._base).flush()

    def __getattr__(self, name):
        return getattr(self._base, name)


_CAPTURE = threading.local()
_CAPTURE_LOCK = threading.Lock()
_CAPTURE_STATE = {"active": 0, "stdout": None, "stderr": None}


@contextlib.contextmanager
def _capture_console(buf):
    """Route this thread's stdout/stderr into `buf`; the proxies are installed while at
    least one capture is active and the original streams restored after the last one."""
    with _CAPTURE_LOCK:
        if _CAPTURE_STATE["active"] == 0:
            _CAPTURE_STATE["stdout"], _CAPTURE_STATE["stderr"] = sys.stdout, sys.stderr
            sys.stdout, sys.stderr = _ThreadRoutedStream(sys.stdout), _ThreadRoutedStream(sys.stderr)
        _CAPTURE_STATE["active"] += 1
    _CAPTURE.buf = buf
    try:
        yield buf
    finally:
        _CAPTURE.buf = None
        with _CAPTURE_LOCK:
            _CAPTURE_STATE["active"] -= 1
            if _CAPTURE_STATE["active"] == 0:
                sys.stdout, sys.stderr = _CAPTURE_STATE["stdout"], _CAPTURE_STATE["stderr"]


def _run_engine_cmd(fn, args_ns) -> str:
    """Run an barcodeid_engine cmd_* function, capturing its console output (this thread only)."""
    buf = io.StringIO()
    with _capture_console(buf):
        try:
            fn(args_ns)
        except SystemExit as e:
            buf.write(f"\n[exit {e.code}]")
        except Exception as e:
            buf.write(f"\n[ERROR] {e}")
    return buf.getvalue()

def _console(text: str):
    safe = (text or "").replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    st.markdown(f'<div class="console">{safe}</div>', unsafe_allow_html=True)

def _data_notice():
    """On the hosted/demo deployment (PUBLIC_MODE), tell users their upload is
    processed server-side and point unpublished or sensitive data to BarcodeID on
    their own computer. No-op when running locally, so the notice never clutters a
    private install."""
    if not PUBLIC_MODE:
        return
    st.markdown(
        '<div style="display:flex;gap:9px;align-items:baseline;'
        'background:#F6F7F8;border:1px solid #D5D9DE;'
        'border-radius:4px;padding:9px 13px;margin:2px 0 12px;font-size:14px">'
        '<span style="font-weight:600;color:#1B1F24;white-space:nowrap">Public server</span>'
        '<span style="color:#5B6470">Sequences are processed on this public server. '
        'For unpublished or sensitive data, install BarcodeID and run it on your own '
        'computer.</span>'
        '</div>', unsafe_allow_html=True)

# Failure markers emitted by the engine / _run_engine_cmd wrapper.
_ERR_MARKERS = ("[ERROR]", "[exit ", "Traceback", "✗")

#: Rough wall-clock per reference record for the two calibrations, measured on the
#: shipped 3088-record DB (quantile 2 h 08 min, nn first pass 50 min). Shown as an
#: estimate only; small user databases finish in seconds.
_CALIB_SEC_PER_RECORD = {"quantile": 2.5, "nn": 1.0}
_RC6_ONLY_MESSAGE = ("The default thresholds could not be fitted for this reference. The database uses the "
                     "fallback thresholds, and every call from it carries the RC6_FALLBACK_ prefix in its reason.")


def _calibrate_two_stage(ref_path: str, n_records: int):
    """Build DB step 5 (T3, rc9): calibrate quantile → nn in one step.

    Stage 1 `--method quantile` writes <ref>_thresholds_quantile.json (rc6 radii +
    the isotonic curves). Stage 2 `--method nn` writes <ref>_thresholds.json, the
    file the default (hybrid) rule reads, carrying the isotonic block from stage 1.
    If stage 2 fails (database too small for nearest-neighbour radii, or any error)
    the quantile file is kept AND copied to <ref>_thresholds.json so the engine
    resolves it, detects the missing nn block and runs the rc6 cascade for this
    database (evaluate.RC6_FALLBACK_PREFIX) — the same behaviour as any DB without
    nn thresholds. Returns (log, mode) with mode "nn" or "rc6".
    """
    log_parts = []
    est = {m: n_records * s for m, s in _CALIB_SEC_PER_RECORD.items()}
    log_parts.append(f"[stage 1/2] fallback thresholds and confidence curves  (≈ {est['quantile']:.0f} s for "
                     f"{n_records} records)")
    log_parts.append(_run_engine_cmd(ENGINE.cmd_calibrate,
                                     SimpleNamespace(ref_fasta=ref_path, mapping=None, out=None,
                                                     method="quantile",
                                                     band=64, max_within=50, max_between=200,
                                                     max_complex=300, seed=0)))
    q_path = ENGINE.thresholds_path_for(ref_path, "rc6")
    nn_path = ENGINE.thresholds_path_for(ref_path, "hybrid")
    if not os.path.exists(q_path) or any(m in log_parts[-1] for m in _ERR_MARKERS):
        log_parts.append("[stage 1/2] FAILED — no thresholds written")
        return "\n".join(log_parts), "failed"
    log_parts.append(f"[stage 2/2] default thresholds  (≈ {est['nn']:.0f} s; cached evidence "
                     f"is reused when fasta + map are unchanged)")
    log_parts.append(_run_engine_cmd(ENGINE.cmd_calibrate,
                                     SimpleNamespace(ref_fasta=ref_path, mapping=None, out=None,
                                                     method="nn",
                                                     band=64, max_within=50, max_between=200,
                                                     max_complex=300, seed=0)))
    nn_ok = os.path.exists(nn_path) and not any(m in log_parts[-1] for m in _ERR_MARKERS)
    if nn_ok:
        try:
            with open(nn_path, encoding="utf-8") as _f:
                nn_ok = ((json.load(_f).get("method") or {}).get("name") == "nn")
        except Exception:
            nn_ok = False
    if nn_ok:
        log_parts.append("[stage 2/2] OK — default thresholds written")
        return "\n".join(log_parts), "nn"
    # Fallback: keep the quantile file, expose it under the name the resolver
    # reads, and record it in the manifest so `identify` can verify it.
    try:
        shutil.copyfile(q_path, nn_path)
        ENGINE.write_manifest_entries(ref_path, {"thresholds": nn_path})
    except Exception as _e:
        log_parts.append(f"[stage 2/2] FAILED — could not install the fallback thresholds as "
                         f"{os.path.basename(nn_path)}: {_e}")
        return "\n".join(log_parts), "failed"
    log_parts.append(f"[stage 2/2] default thresholds not fitted — fallback thresholds kept as "
                     f"{os.path.basename(nn_path)}. {_RC6_ONLY_MESSAGE}")
    return "\n".join(log_parts), "rc6"


def _console_on_error(log: str):
    """Surface the captured console ONLY when a step failed. Successful steps stay
    clean (no Console output panel) — keeps the build pipeline uncluttered."""
    if log and any(m in log for m in _ERR_MARKERS):
        with st.expander("Console output (error details)", expanded=True):
            _console(log)

def _safe_upload_name(name: str, default: str = "reference.fasta") -> str:
    """Reduce an uploaded filename to a safe basename inside WORKSPACE.

    An uploaded file's name is client-controlled. Using it directly to build a
    path (WORKSPACE / name) would let a crafted name like '../../etc/passwd'
    escape the workspace. Strip every directory component (both / and \\), then
    keep only a conservative whitelist so nothing can traverse or hide."""
    raw = str(name or "").replace("\\", "/").split("/")[-1]
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", raw).lstrip(".")
    return (safe or default)[:128]

_looks_like_fasta = db_maintenance.looks_like_fasta   # §5 input sniff

def _parse_fasta_text(text: str):
    """Parse FASTA via the engine's robust reader using a unique temp file.

    A per-call random temp name avoids collisions when several people use the
    live demo at the same time (a shared fixed filename would overwrite).
    """
    import tempfile
    # Strip a leading UTF-8 BOM: the engine opens files as plain 'utf-8', so a
    # BOM would fuse onto the first '>' and the header would be missed entirely.
    text = db_maintenance.strip_bom_text(text)
    fd, tmp_name = tempfile.mkstemp(suffix=".fasta", prefix="barcodeid_q_")
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
        return read_queries_generic(str(tmp))
    finally:
        try:
            tmp.unlink()
        except OSError:
            pass

def _identify(queries, idx_path, thr_path, map_path, top_k, band):
    """Run identification, return a results DataFrame."""
    ki, ref_db, meta, thr, rows = load_verified_resources(idx_path, thr_path, map_path)
    _names = reporting_names_for(map_path)
    if _names is None:
        st.warning(NO_REPORTING_NAMES_WARNING)     # run-level, not a per-query field
    _public_notes = _PUBLIC_NOTES_CACHE.get(map_path) or ENGINE.read_public_notes(
        os.path.join(os.path.dirname(map_path) or ".", "public_notes.csv"))
    total = len(queries)
    progress = st.progress(0, text=f"Identifying 0 / {total}…")
    rows_out = []
    for i, (qid, qseq) in enumerate(queries):
        # D23-E11: screen every query before it reaches the aligner. QC issues warn
        # (as the CLI's M3); a query longer than QUERY_MAX_SEQUENCE_LENGTH is never
        # aligned -- the DP is (na+1)(nb+1) x 6 matrices, one contig can OOM the server.
        _qc_ok, _qc_issues = check_sequence_quality(qseq, qid, is_query=True)
        qc_note = ("QC: " + "; ".join(_qc_issues)) if _qc_issues else ""
        not_processed = len(qseq) > QUERY_MAX_SEQUENCE_LENGTH
        if not_processed:
            out = {"status": "error",
                   "message": (f"Query too long: {len(qseq)} bp (max {QUERY_MAX_SEQUENCE_LENGTH} bp); "
                               f"not aligned -- trim it to the ITS1-5.8S-ITS2 region")}
        else:
            out = run_query(qid, qseq, ki, ref_db, meta, thr, rows,
                            top_k=top_k, reps=3, band=band)
        progress.progress((i + 1) / total, text=f"Identifying {i+1} / {total}…")
        sample = normalize_sample_id(qid)
        # normalize_sample_id() strips every space, which turns a full FASTA
        # description into an unreadable run-on. Keep it for the export (stable
        # id), but show the accession token and the description separately — the
        # split BLAST uses.
        sample_short = (str(qid).strip().split() or [sample])[0]
        description = " ".join(str(qid).split())
        if out.get("status") != "success":
            # D84-14 (Q18, P1-P2): an error record of run_query -- no k-mer candidate, retrieval floor, no valid
            # candidate, coverage floor -- means the engine found no usable match; the CLI writes it as
            # Primary_Level = unknown with the message as Primary_Reason, and so does the app (name "—"). Only a
            # query the app did not pass to the engine (too long) is an error, reported as "Not processed".
            rows_out.append({
                "Sample": sample, "Query": sample_short, "Description": description,
                "Level": "error" if not_processed else "unknown",
                "Identification": "Not processed" if not_processed else "—",
                "Confidence": 0.0, "Calibrated": None, "K2P": float("nan"),
                "MatchedRef": "—", "MatchedStrain": "", "IsType": False,
                "RunnerUp": "—", "Margin": float("nan"), "GapResolved": False,
                "Reason": out.get("message", "") + (f" | {qc_note}" if qc_note else ""),
                "Species_ID": "—", "Species_K2P": float("nan"), "Species_Conf": 0.0,
                "Complex_ID": "—", "Complex_K2P": float("nan"),
                "Genus_ID": "—", "Genus_K2P": float("nan"), "Recommendations": "",
                "ComplexNote": "", "AmbiguousCandidates": "",
                "Zone": "", "Warnings": qc_note, "SpeciesGroup": "", "Group_Members": "",
                "Display_Name": "",
            })
            continue
        sp, cx, gn = out["species"], out["complex"], out["genus"]
        _cal = out.get("calibrated_confidence")
        _bc = out.get("barcoding", {})
        rows_out.append({
            "Sample": sample,
            "Query": sample_short,
            "Description": description,
            "Level": out["primary_level"],
            "Identification": out.get("primary_name") or "—",
            "Confidence": round(out.get("primary_confidence", 0.0), 2),
            "Calibrated": (round(_cal, 2) if _cal is not None else None),
            "K2P": sp.get("k2p", float("nan")),
            "MatchedRef": _bc.get("nearest_ref") or "—",
            "MatchedStrain": _bc.get("nearest_strain") or "",
            "IsType": bool(_bc.get("nearest_is_type")),
            "RunnerUp": _bc.get("runner_up") or "—",
            "Margin": _bc.get("margin", float("nan")),
            "GapResolved": bool(_bc.get("gap_resolved", False)),
            "Reason": out.get("primary_reason", ""),
            "Species_ID": sp.get("identified") or "—",
            "Species_K2P": sp.get("k2p", float("nan")),
            "Species_Conf": sp.get("confidence_score", 0.0),
            "Complex_ID": cx.get("identified") or "—",
            "Complex_K2P": cx.get("k2p", float("nan")),
            "Genus_ID": gn.get("identified") or "—",
            "Genus_K2P": gn.get("k2p", float("nan")),
            "Recommendations": " | ".join(out.get("recommendations", [])),
            # T3b: report-facing note (public_notes.csv), never the internal curator
            # note; empty when the species has no public note.
            "ComplexNote": ENGINE.public_note_for(out, _public_notes),
            "AmbiguousCandidates": "; ".join(
                f"{c['species']} ({c['k2p']:.4f})"
                for c in (out.get("ambiguous_candidates") or [])
            ),
            # T3 (rc9): zone of the species evaluator (INTRA / INTER / OUT), the
            # engine's run warnings (e.g. rc6 fallback for a DB without nn
            # thresholds), and the species_group block as JSON so the export keeps
            # it verbatim (members, min_k2p_members, label, note + per-member K2P).
            "Zone": str(sp.get("zone") or "").upper(),
            "Warnings": "; ".join((out.get("warnings") or []) + ([qc_note] if qc_note else [])),
            "SpeciesGroup": (json.dumps({**out["species_group"],
                                         # T3b: the card shows the members' PUBLIC notes
                                         "note": ENGINE.public_note_for(out, _public_notes),
                                         "member_rows": _species_group_members(
                                             {**out, "_query_seq": qseq}, ref_db, meta)},
                                        ensure_ascii=False)
                             if out.get("species_group") else ""),
            # rc9-fix: flat member list for spreadsheets ("; "-separated), empty
            # unless the call is an ITS group. Last export column.
            "Group_Members": "; ".join((out.get("species_group") or {}).get("members") or []),
            # D84-17 B4: candidate species of a complex call for the detail panel. Display only: not in export_cols.
            "ComplexMembers": (json.dumps(cx.get("members_evaluated") or [], ensure_ascii=False)
                               if out.get("primary_level") == "complex" else ""),
            # D48-N1: de Hoog 2023 display name of the call (export column, last).
            "Display_Name": display_name_for(out["primary_level"], out.get("primary_name"),
                                             _names),
        })
    progress.empty()
    return pd.DataFrame(rows_out)

def _default_job_title(queries) -> str:
    """Name a run from its first sequence, the way BLAST pre-fills Job Title —
    an unnamed run is useless in a history list."""
    first = normalize_sample_id(str(queries[0][0]).split()[0].split("|")[0]) if queries else "run"
    extra = f" +{len(queries) - 1}" if len(queries) > 1 else ""
    return f"{first}{extra}"

def _remember_recent(rid: str, title: str, n: int) -> None:
    """Keep this session's recent runs so a user can flip back without re-running."""
    recent = [r for r in st.session_state.get("recent_runs", []) if r.get("rid") != rid]
    recent.insert(0, {"rid": rid, "title": title, "n": n,
                      "when": time.strftime("%H:%M")})
    st.session_state["recent_runs"] = recent[:RECENT_MAX]

def _open_run(rid: str) -> bool:
    """Load a saved run into the session. Returns False for a bad/expired link."""
    run = db_results.load_run(RESULTS_DIR, rid, ttl_hours=RESULT_TTL_H)
    if not run:
        return False
    st.session_state["results_df"] = pd.DataFrame(run.get("records") or [])
    _reset_detail()
    st.session_state["rid"] = run["rid"]
    st.session_state["job_title_used"] = run.get("job_title") or "Untitled run"
    st.session_state["opened_run_meta"] = {
        "database": run.get("database"), "preset": run.get("preset"),
        "top_k": run.get("top_k"), "created_at": run.get("created_at"),
    }
    return True

def _share_link(rid: str) -> str:
    """The address of this run: the page address from the browser, plus ?rid=."""
    try:
        base = str(st.context.url or "").split("?")[0]
    except Exception:
        base = ""
    return f"{base}?rid={rid}" if base else f"?rid={rid}"


def _edit_input() -> None:
    st.session_state["paste_fasta"] = st.session_state.get("last_input_text", "")
    st.session_state["editing_input"] = True


def _new_run() -> None:
    for _k in ("results_df", "rid", "job_title_used", "opened_run_meta", "last_input_text", "input_source",
               "editing_input", "level_filter", "run_warnings", *_DETAIL_KEYS):
        st.session_state.pop(_k, None)
    st.session_state["paste_fasta"] = ""
    st.session_state["job_title"] = ""
    st.session_state["upload_gen"] = st.session_state.get("upload_gen", 0) + 1   # a new, empty upload widget
    st.query_params.clear()


def _load_examples() -> None:
    st.session_state["paste_fasta"] = EXAMPLES_FASTA.read_text(encoding="utf-8")


def _render_run_strip() -> None:
    """D84-17 B1: the input of a finished run, folded into one strip above its results."""
    df = st.session_state["results_df"]
    rid = st.session_state.get("rid")
    title = st.session_state.get("job_title_used") or "Untitled run"
    src = st.session_state.get("input_source")
    meta = st.session_state.get("opened_run_meta") or {}
    what = f"{len(df):,} sequences" + (f", {src}" if src else "")
    kept = f" · kept for {RESULT_TTL_H:.0f} hours" if rid else ""
    with st.container(key="runstrip"):
        with st.container(horizontal=True, gap="small", vertical_alignment="center"):
            st.markdown(f'<span class="rs-title">Run {_esc(title)}</span> '
                        f'<span class="muted">· {_esc(what)}{kept}</span>', unsafe_allow_html=True)
            if rid:
                st.markdown(f'<span class="mono muted-sm">?rid={_esc(rid)}</span>', unsafe_allow_html=True)
                with st.popover("Copy link", key="copy_link"):
                    st.code(_share_link(rid), language=None)
                    st.caption("Use the copy button at the right of the box.")
            st.button("Edit input", key="edit_input", on_click=_edit_input)
            st.button("New run", key="new_run", type="primary", on_click=_new_run)
        bits = []
        if meta.get("database"):
            bits.append(f"database: {meta['database']}")
        if meta.get("preset"):
            bits.append(f"preset: {SEARCH_PRESETS.get(meta['preset'], {}).get('label', meta['preset'])}")
        if meta.get("created_at"):
            bits.append(str(meta["created_at"]).replace("T", " ").rstrip("Z"))
        if bits:
            st.markdown(f'<p class="muted-sm" style="margin:0">{_esc(" · ".join(bits))}</p>', unsafe_allow_html=True)
        # D84-17 A5: a non-default retrieval depth is said here, on the run itself.
        if meta.get("top_k") and int(meta["top_k"]) != SEARCH_PRESETS[SEARCH_PRESET_DEFAULT]["top_k"]:
            st.markdown(f'<p class="status-warn" style="margin:0">{_esc(_non_default_depth_note(int(meta["top_k"])))}</p>',
                        unsafe_allow_html=True)
        for _w in st.session_state.get("run_warnings") or []:
            st.markdown(f'<p class="status-warn" style="margin:0">{_esc(_w)}</p>', unsafe_allow_html=True)


#: Order of the level filters and of the outcomes (the article's order), then the app's own "error".
LEVEL_ORDER = ("species", "complex", LEVEL_SPECIES_GROUP, "genus", "unknown", "error")
#: D84-17 B5: what the laboratory does next, by level (the reporting levels of the article).
NEXT_STEP = {
    "species": "Report the species.",
    "complex": "Report the complex. Use the recommended second locus when the species is needed.",
    LEVEL_SPECIES_GROUP: "Report the listed candidate species. Use the recommended second locus when the species "
                         "is needed.",
    "genus": "Report the genus. The species may be absent from the reference; use another marker or method.",
    "unknown": "The isolate may lie outside the reference; use another marker or method.",
}
_LEVEL_TEXT_COLOR = {"species": "#1B1F24", "complex": "#1D4E89", LEVEL_SPECIES_GROUP: "#8A4504",
                     "genus": "#1B1F24", "unknown": "#5B6470", "error": "#5B6470"}
_LABEL_LEVEL = {v: k for k, v in LEVEL_LABELS.items()}


def _complex_display(name) -> str:
    """'Candida_parapsilosis_cpx' -> 'Candida parapsilosis complex' (display only; files keep the value)."""
    s = str(name or "").strip()
    if not s or s in ("—", "N/A", "nan", "None"):
        return ""
    s = re.sub(r"[_ ]?cpx$", "", s, flags=re.I).replace("_", " ").strip()
    return f"{s} complex"


def _display_ids(df: pd.DataFrame) -> list:
    """The id shown on screen for each row: the FASTA header up to its first space and its first "|"
    (FJ534878.1|Cryptococcus_gattii|... -> FJ534878.1). Rows whose short id is not unique in the run show the full
    header instead, so two sequences are never shown under one id. Display only: Sample and Query keep their values."""
    full = [str(d if str(d or "").strip() else (q if str(q or "").strip() else s))
            for d, q, s in zip(df.get("Description", df["Sample"]), df.get("Query", df["Sample"]), df["Sample"])]
    short = [(f.split()[0] if f.split() else f).split("|")[0] for f in full]
    seen = {}
    for s in short:
        seen[s] = seen.get(s, 0) + 1
    return [f if seen[s] > 1 else s for s, f in zip(short, full)]


def _table_name(level: str, name) -> str:
    s = str(name if name is not None else "")
    if level == "complex":
        return _complex_display(s) or "—"
    if level in ("unknown", "error"):
        return "Not processed" if level == "error" else "—"
    return s.replace("_", " ") if s not in ("", "nan", "None") else "—"


def _name_html(level: str, name) -> str:
    """The call's name in the detail panel: Latin names in italics, never an internal suffix."""
    if level == "unknown":
        return "No identification"
    if level == "error":
        return "Not processed"
    s = str(name or "").strip()
    if level == "complex":
        base = _complex_display(s)[: -len(" complex")] if _complex_display(s) else s
        return f"<i>{_esc(base)}</i> complex"
    return f"<i>{_esc(s.replace('_', ' ')).replace('/', '/<wbr>')}</i>"


def _candidates_html(rows) -> str:
    """Candidate species · K2P · Species complex (ITS species group and complex calls)."""
    cells = "".join(
        f'<tr><td><i>{_esc(str(m.get("species") or "").replace("_", " "))}</i></td>'
        f'<td class="num">{_fmt_k2p(m.get("k2p"))}</td>'
        f'<td>{_name_html("complex", m.get("complex")) if _complex_display(m.get("complex")) else "—"}</td></tr>'
        for m in rows)
    return ('<table class="cand"><tr><th>Candidate species</th><th class="num">K2P</th>'
            f'<th>Species complex</th></tr>{cells}</table>')


def _render_detail(row) -> None:
    """D84-17 B4: one sequence, top to bottom: query and level, name, one sentence, candidates, next step,
    nearest reference record, notes, technical details."""
    level = row["Level"]
    conf, k2p, cal = row["Confidence"], row["K2P"], row.get("Calibrated")
    has_cal = cal is not None and pd.notna(cal)
    q = row.get("_shown") or row.get("Query", row["Sample"])
    sg = json.loads(row["SpeciesGroup"]) if (level == LEVEL_SPECIES_GROUP
                                              and str(row.get("SpeciesGroup") or "").strip()) else None
    head = (f'<div class="dp-head"><span class="dp-q">{_esc(q)}</span> · '
            f'<span class="lv {LEVEL_CLASS.get(level, "lv-error")}">{_esc(LEVEL_LABELS.get(level, level))}</span></div>')
    if row.get("Description"):
        head += f'<div class="muted-sm">Description: {_esc(row["Description"])}</div>'
    st.markdown(head + f'<div class="dp-name">{_name_html(level, row["Identification"])}</div>',
                unsafe_allow_html=True)

    score = f" Confidence score {cal:.1f}%." if has_cal else " No confidence score."
    reason = str(row.get("Reason") or "")
    if level == LEVEL_SPECIES_GROUP:
        n = len((sg or {}).get("members") or (sg or {}).get("member_rows") or [])
        sentence = (f"ITS cannot separate these {n} species. The query lies within the species threshold of each. "
                    "No confidence score is given for an ITS species group.")
    elif level in ("species", "complex", "genus"):
        sentence = dict((lv, txt) for lv, _n, txt in OUTCOMES)[level] + score
    elif level == "unknown":
        sentence = "The isolate may lie outside the reference."
    else:
        sentence = "This sequence was not processed."
    st.markdown(f"<p>{_esc(sentence)}</p>", unsafe_allow_html=True)
    if level in ("unknown", "error") and reason:
        st.markdown(f'<p class="muted-sm">Reason: {_esc(reason)}</p>', unsafe_allow_html=True)

    if sg:
        rows = sg.get("member_rows") or [{"species": m, "k2p": float("nan"), "complex": ""}
                                         for m in (sg.get("members") or [])]
        st.markdown(_candidates_html(rows), unsafe_allow_html=True)
    elif level == "complex" and str(row.get("ComplexMembers") or "").strip():
        rows = [{"species": m.get("species"), "k2p": m.get("k2p"), "complex": row.get("Complex_ID")}
                for m in json.loads(row["ComplexMembers"])]
        st.markdown(_candidates_html(rows), unsafe_allow_html=True)

    if level in NEXT_STEP:
        st.markdown(f'<div class="next-step"><div class="ns-title">Next step for the laboratory</div>'
                    f'<div>{_esc(NEXT_STEP[level])}</div></div>', unsafe_allow_html=True)

    _mref = str(row.get("MatchedRef") or "—")
    if _mref != "—":
        _mstrain = str(row.get("MatchedStrain") or "")
        _is_type = bool(row.get("IsType", False))
        st.markdown(f'<p class="muted">Nearest reference record: <span class="mono dp-ref">{_esc(_mref)}</span>'
                    + (f" · {_esc(_mstrain)}" if _mstrain else "")
                    + (" · type material" if _is_type else " · not type material") + "</p>"
                    + ("" if _is_type else '<p class="muted-sm">This is not the name-bearing type strain — the '
                                             'species label rests on that reference being correctly identified.</p>'),
                    unsafe_allow_html=True)

    # Notes: the public note of the call (or of the group's members), tied candidates, the engine's
    # recommendations as written, and the warnings of the run.
    notes = []
    _note = str((sg or {}).get("note") or "").strip() if sg else str(row.get("ComplexNote") or "").strip()
    if _note:
        notes.append(f"<p>{_esc(_note)}</p>")
    _amb = str(row.get("AmbiguousCandidates") or "").strip()
    if _amb:
        notes.append(f"<p>Tied candidates (no complex on record): <i>{_esc(_amb)}</i></p>")
    if row.get("Recommendations"):
        notes.append(f'<p class="eng-note">{_esc(row["Recommendations"])}</p>')
    _warn = str(row.get("Warnings") or "").strip()
    if _warn:
        notes.append(f"<p>{_esc(_warn)}</p>")
    if notes:
        st.markdown('<div class="notes-title">Notes</div>' + "".join(notes), unsafe_allow_html=True)

    with st.expander("Technical details", expanded=False):
        _zone = str(row.get("Zone") or "").strip()
        _sub = [f"zone {_esc(_zone)}"] if _zone else []
        _sub.append(f"confidence score {cal:.1f}%" if has_cal
                    else ("confidence score n/a (group)" if level == LEVEL_SPECIES_GROUP else "no confidence score"))
        _sub.append(_esc(reason))
        st.markdown(f'<span class="muted-sm">{" · ".join(_sub)}</span>', unsafe_allow_html=True)
        _score_txt = "" if level == LEVEL_SPECIES_GROUP else f" · match score (heuristic) {conf:.1f}%"
        st.markdown(f'<p class="muted-sm">K2P distance {_fmt_k2p(k2p)}{_score_txt}</p>', unsafe_allow_html=True)
        sp_id = _esc(str(row.get("Species_ID", "—")).replace("_", " "))
        cx_id = _esc(_complex_display(row.get("Complex_ID")) or "—")
        gn_id = _esc(str(row.get("Genus_ID", "—")))
        _sp_score = "" if level == LEVEL_SPECIES_GROUP else f" · {row.get('Species_Conf', 0.0):.1f}% (heuristic)"
        st.markdown(
            '<div class="detail-grid">'
            f'<div class="detail-cell"><div class="dc-label">Nearest species</div><div class="dc-val"><i>{sp_id}</i></div>'
            f'<div class="dc-val">K2P {_fmt_k2p(row.get("Species_K2P"))}{_sp_score}</div></div>'
            f'<div class="detail-cell"><div class="dc-label">Nearest complex</div><div class="dc-val">{cx_id}</div>'
            f'<div class="dc-val">K2P {_fmt_k2p(row.get("Complex_K2P"))}</div></div>'
            f'<div class="detail-cell"><div class="dc-label">Nearest genus</div><div class="dc-val">{gn_id}</div>'
            f'<div class="dc-val">K2P {_fmt_k2p(row.get("Genus_K2P"))}</div></div></div>', unsafe_allow_html=True)
        _ru = _esc(str(row.get("RunnerUp", "—")).replace("_", " "))
        _gap_txt = ("barcoding gap ✓" if bool(row.get("GapResolved", False))
                    else "no ITS gap — species complex (consider a second marker)")
        st.markdown(f'<p class="muted-sm">Nearest other species: <i>{_ru}</i> · margin K2P '
                    f'{_fmt_k2p(row.get("Margin"))} · {_gap_txt}</p>', unsafe_allow_html=True)


_ROW_H = 34   # px, rows and header of the results table


_DETAIL_KEYS = ("results_table", "_detail_row", "_detail_seen")


def _reset_detail() -> None:
    """The table changed (filter, Find, another run): the old row number means nothing in the new view, so the detail
    panel shows the first row of the new list."""
    for _k in _DETAIL_KEYS:
        st.session_state.pop(_k, None)


def _set_level_filter(level: str) -> None:
    st.session_state["level_filter"] = level
    _reset_detail()


def _detail_row(n_rows: int) -> int:
    """D84-24 B2: the row of the detail panel. A click on any cell of a row chooses the row, and so does its check box;
    Streamlit reports both, and the one that changed last wins. Until a click, and when the choice is not in the table,
    the first row. The check box is then put on that row (the clicked cell stays selected), so the two never
    disagree."""
    def _part(obj, key):
        try:
            return list(obj[key] or [])
        except (KeyError, TypeError):
            return []
    try:
        sel = (st.session_state.get("results_table") or {})["selection"] or {}
    except (KeyError, TypeError):
        sel = {}
    rows = [int(r) for r in _part(sel, "rows")]
    cells = [(int(c[0]), str(c[1])) for c in _part(sel, "cells")]
    seen = st.session_state.get("_detail_seen") or {"rows": [], "cells": []}
    pick = int(st.session_state.get("_detail_row", 0))
    if cells and cells != seen["cells"]:
        pick = cells[0][0]
    elif rows and rows != seen["rows"]:
        pick = rows[0]
    if not 0 <= pick < n_rows:
        pick = 0
    keep = [c for c in cells if c[0] == pick]
    st.session_state["_detail_row"] = pick
    st.session_state["_detail_seen"] = {"rows": [pick], "cells": keep}
    st.session_state["results_table"] = {"selection": {"rows": [pick], "columns": [], "cells": keep}}
    return pick


def _render_results(df: pd.DataFrame):
    """D84-17 B2-B4: level filters with counts (instead of the summary tiles and the Level multiselect), then the
    table and the detail of the selected row side by side."""
    n_total = len(df)
    counts = {lv: int((df["Level"] == lv).sum()) for lv in LEVEL_ORDER}
    shown = df.assign(_shown=_display_ids(df)) if n_total else df
    flt = st.session_state.get("level_filter", "all")
    if flt != "all" and counts.get(flt, 0) == 0:
        flt = "all"

    export_cols = ["Sample", "Query", "Description", "Level", "Identification",
                   "Calibrated", "Confidence", "K2P",
                   "MatchedRef", "MatchedStrain", "IsType",
                   "RunnerUp", "Margin", "GapResolved",
                   "Species_ID", "Species_K2P", "Species_Conf",
                   "Complex_ID", "Complex_K2P", "ComplexNote",
                   "Genus_ID", "Genus_K2P", "AmbiguousCandidates",
                   "Recommendations", "Reason",
                   "Zone", "Warnings", "SpeciesGroup", "Group_Members", "Display_Name"]
    # Export the FULL result set, not the filtered view — filters are for reading,
    # downloads are the record of the run. Select only columns that exist: a run
    # reopened from an older permalink predates the newer fields.
    _exp = df[[c for c in export_cols if c in df.columns]]
    # One row, wrapping when narrow: the level filters, then Find and the two downloads (mock_results.html).
    with st.container(horizontal=True, gap="small", vertical_alignment="center", key="level_filters"):
        st.button(f"All {n_total}", key="flt_all", type="primary" if flt == "all" else "secondary",
                  on_click=_set_level_filter, args=("all",))
        for lv in LEVEL_ORDER:
            if lv == "error" and counts[lv] == 0:
                continue                     # "Error" appears only when there is one
            st.button(f"{LEVEL_LABELS[lv]} {counts[lv]}", key=f"flt_{lv}",
                      type="primary" if flt == lv else "secondary", disabled=counts[lv] == 0,
                      on_click=_set_level_filter, args=(lv,))
        _q = st.text_input("Find", key="flt_q", placeholder="Find: sample or species", width=220, on_change=_reset_detail,
                           label_visibility="collapsed", help="Case-insensitive substring match.")
        # rc9-fix: BOM so Excel reads the download as UTF-8; JSON stays plain UTF-8.
        st.download_button("CSV", data=_exp.to_csv(index=False).encode("utf-8-sig"),
                           file_name="barcodeid_results.csv", mime="text/csv", key="dl_csv",
                           help="All sequences of this run, whatever the filter.")
        st.download_button("JSON", data=_exp.to_json(orient="records", indent=2).encode("utf-8"),
                           file_name="barcodeid_results.json", mime="application/json", key="dl_json",
                           help="All sequences of this run, whatever the filter.")

    view = shown if flt == "all" else shown[shown["Level"] == flt]
    if _q.strip():
        _needle = _q.strip().lower()
        view = view[view["Sample"].str.lower().str.contains(_needle, na=False)
                    | view["Identification"].astype(str).str.lower().str.contains(_needle, na=False)]
    view = view.reset_index(drop=True)
    if view.empty:
        st.info("No sequences match these filters.")
        return

    _cal = view["Calibrated"] if "Calibrated" in view.columns else pd.Series([None] * len(view))
    _tbl = pd.DataFrame({
        "Query": view["_shown"],
        "Identification": [_table_name(lv, n) for lv, n in zip(view["Level"], view["Identification"])],
        "Level": [LEVEL_LABELS.get(lv, lv) for lv in view["Level"]],
        "Confidence score": [("no score" if lv == LEVEL_SPECIES_GROUP
                              else ("—" if lv in ("unknown", "error") or c is None or pd.isna(c) else f"{c:.1f}%"))
                             for lv, c in zip(view["Level"], _cal)],
        "K2P": view["K2P"],
    })
    _pick = _detail_row(len(_tbl))
    _styled = (_tbl.style
               .apply(lambda r: ["background-color: #EEF3F9" if r.name == _pick else "" for _ in r], axis=1)
               .format({"Level": lambda v: ("○ " if v == LEVEL_LABELS["unknown"] else
                                            ("" if v == LEVEL_LABELS["error"] else "● ")) + v,
                        "K2P": lambda v: "—" if v is None or pd.isna(v) else f"{v:.4f}"})
               .map(lambda v: f"color: {_LEVEL_TEXT_COLOR.get(_LABEL_LEVEL.get(v, ''), '#1B1F24')}",
                    subset=["Level"]))

    # Identification has no fixed width (it takes the width of its content); the four short columns are set to the
    # width of theirs, so the table needs no horizontal scroll at 1280 px.
    left, right = st.columns([3, 2], gap="small")
    with left:
        _event = st.dataframe(
            # The table ends after its last row: header and rows share one row height, plus the 1 px frame top and
            # bottom; beyond 520 px it scrolls.
            _styled, width="stretch", hide_index=True, row_height=_ROW_H,
            height=min(520, _ROW_H * (len(_tbl) + 1) + 2),
            # A click on any cell, or on the check box, chooses the row of the detail panel (_detail_row).
            on_select="rerun", selection_mode=["single-row", "single-cell"], key="results_table",
            column_config={
                "Query": st.column_config.TextColumn(
                    "Query", width=90, help="Your FASTA header up to its first space or \"|\". "
                                  "The full header is in the detail panel."),
                # A fixed width, so the table never scrolls sideways: the row marker (44 px from 1,001 rows on),
                # 90 + 212 + 128 + 114 + 66 px of columns and the 10 px vertical scrollbar fit the 666 px inside the
                # frame at a 1200 px page. Longer names are cut here and shown whole in the detail panel.
                "Identification": st.column_config.TextColumn("Identification", width=212),
                "Level": st.column_config.TextColumn("Level", width=128),
                "Confidence score": st.column_config.TextColumn(
                    "Confidence score", alignment="right", width=114,
                    help="Fitted on the reference. It is not the probability that a call is correct "
                         "when the species is missing from the reference."),
                "K2P": st.column_config.NumberColumn(
                    "K2P", alignment="right", width=66,
                    help="Kimura 2-parameter distance to the nearest reference record. 0 = identical."),
            },
        )
    with right:
        with st.container(border=True, key="detail_panel"):
            _render_detail(view.iloc[_pick])

# ═══════════════════════════════════════════════════════════════════════════
# PAGE SHELL — top bar (brand · navigation · reference), About page   (D84-17, no sidebar)
# ═══════════════════════════════════════════════════════════════════════════
@st.cache_data(show_spinner=False, max_entries=16)
def _map_stats(reporting_map_path: str, _mtime: float) -> tuple:
    """(records, species) of a database, read from its reporting map: one row per reference record, species by
    binomial. The mtime is part of the key through the path/mtime pair passed by the caller."""
    with open(reporting_map_path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    return len(rows), len({(r.get("binomial") or "").strip() for r in rows if (r.get("binomial") or "").strip()})


def _db_stats(reporting_map_path: str):
    try:
        return _map_stats(reporting_map_path, os.path.getmtime(reporting_map_path))
    except (OSError, ValueError, csv.Error):
        return None


def _selected_db(dbs):
    """(db_id, entry) chosen in the Identify page's "Reference database" section (session key db_sel)."""
    ids = [db_id for db_id, _ in dbs]
    cur = st.session_state.get("db_sel")
    i = ids.index(cur) if cur in ids else 0
    return dbs[i]


def _render_top_bar() -> str:
    """One row: BarcodeID + version · Identify | Build database | About · the reference in use. Returns the page."""
    reg, owner = _registry(), _owner()
    dbs = _list_databases(reg, owner)
    ref_txt = ""
    if dbs:
        _id, entry = _selected_db(dbs)
        stats = _db_stats(entry.get("paths", {}).get("reporting_map", ""))
        counts = (f'<span class="tb-counts"> · {stats[0]:,} sequences · {stats[1]:,} species</span>'
                  if stats else "")
        ref_txt = (f'Reference: <span class="tb-db">{_esc(entry.get("display_name", ""))}</span>{counts}')
    with st.container(key="topbar"):
        c_brand, c_nav, c_ref = st.columns([2, 4, 5], vertical_alignment="center")
        c_brand.markdown(f'<div class="tb-brand" title="{_esc(HEADER_LABEL)}"><span class="tb-name">BarcodeID</span>'
                         f'<span class="version-pill">{_esc(RELEASE_LABEL)}</span></div>', unsafe_allow_html=True)
        with c_nav:
            page = st.radio("Page", NAV_PAGES, horizontal=True, key="nav", label_visibility="collapsed")
        c_ref.markdown(f'<div class="tb-ref">{ref_txt}</div>', unsafe_allow_html=True)
    return page or NAV_PAGES[0]


#: The five outcomes in the order of the article: (level, name, one sentence).
OUTCOMES = [
    ("species", "Species", "One species lies within the species threshold."),
    ("complex", "Species complex", "The species within the threshold belong to one declared complex."),
    ("species_group", "ITS species group", "Several species that ITS cannot separate and that share no complex."),
    ("genus", "Genus", "No species within the threshold; the nearest record is within the genus threshold."),
    ("unknown", "No identification", "The isolate may lie outside the reference."),
]
LEVEL_CLASS = {"species": "lv-species", "complex": "lv-complex", "species_group": "lv-group",
               "genus": "lv-genus", "unknown": "lv-unknown", "error": "lv-error"}


def _outcomes_html() -> str:
    rows = "".join(f'<div class="oc-row"><span class="lv {LEVEL_CLASS[lv]} oc-name">{name}</span>'
                   f'<div class="oc-text">{text}</div></div>' for lv, name, text in OUTCOMES)
    return f'<div class="outcomes"><div class="oc-head">What BarcodeID reports</div>{rows}</div>'


def render_about():
    st.markdown("<h1>About BarcodeID</h1>", unsafe_allow_html=True)
    left, right = st.columns([3, 2], gap="large")
    with left:
        st.markdown(
            '<p>BarcodeID identifies fungi from an ITS sequence against a curated reference of clinical fungi. '
            'Each sequence is reported at the level that ITS supports: species, species complex, ITS species group '
            'or genus; otherwise no identification is returned. You can also build and calibrate a reference '
            'database of your own.</p>'
            f'<p class="muted">{_esc(HEADER_LABEL)} · Apache License 2.0</p>'
            '<p class="muted">Author: Tran Tuan Khoi</p>', unsafe_allow_html=True)
    with right:
        st.markdown(_outcomes_html(), unsafe_allow_html=True)


def _search_settings() -> int:
    """Search effort (BLAST's "Optimize for"): named presets, the raw retrieval depth behind an override. Returns
    top-K, the number of references retrieved before K2P scoring."""
    _preset = st.radio(
        "Optimize for", list(SEARCH_PRESETS.keys()), key="search_preset",
        format_func=lambda p: SEARCH_PRESETS[p]["label"],
        **({} if "search_preset" in st.session_state else {"index": SEARCH_PRESET_DEFAULT_INDEX}),
    )
    st.markdown(f'<p class="muted-sm" style="margin:-4px 0 6px">{SEARCH_PRESETS[_preset]["blurb"]}</p>',
                unsafe_allow_html=True)
    _preset_k = SEARCH_PRESETS[_preset]["top_k"]
    if st.checkbox("Set retrieval depth manually", key="topk_override"):
        top_k = st.slider("Top-K candidates", 20, 100, step=10, key="topk_manual",
                          **({} if "topk_manual" in st.session_state else {"value": _preset_k}),
                          help="Nearest references retrieved before K2P scoring. "
                               "Higher = more thorough, slightly slower.")
    else:
        top_k = _preset_k
        st.caption(f"Top-K candidates = {top_k} (from the “{SEARCH_PRESETS[_preset]['label']}” preset)")
    if top_k != SEARCH_PRESETS[SEARCH_PRESET_DEFAULT]["top_k"]:
        st.markdown(f'<p class="status-warn">{_esc(_non_default_depth_note(top_k))}</p>', unsafe_allow_html=True)
        # A callback: the two widgets above are already drawn on this run, so their state can only be set before
        # the next one.
        st.button("Restore defaults", key="restore_defaults", on_click=_restore_search_defaults)
    return top_k


def _restore_search_defaults() -> None:
    st.session_state["search_preset"] = SEARCH_PRESET_DEFAULT
    st.session_state["topk_override"] = False
    st.session_state.pop("topk_manual", None)


def _non_default_depth_note(top_k: int) -> str:
    return (f"Non-default retrieval depth ({top_k} vs {SEARCH_PRESETS[SEARCH_PRESET_DEFAULT]['top_k']}) — "
            f"record this if you report these results.")


def _render_recent_runs() -> None:
    """This session's runs (BLAST's Recent Results): reopen one without re-running it."""
    _recent = st.session_state.get("recent_runs", [])
    if not _recent:
        return
    st.markdown('<div class="section-label">Recent runs</div>', unsafe_allow_html=True)
    with st.container(key="recent_runs"):
        for _r in _recent:
            _is_cur = _r["rid"] == st.session_state.get("rid")
            if st.button(f"{_r['title'][:40]} · {_r['n']} sequences", key=f"recent_{_r['rid']}",
                         width="stretch", disabled=_is_cur, help=f"?rid={_r['rid']} · {_r['when']}"):
                if _open_run(_r["rid"]):
                    st.query_params["rid"] = _r["rid"]
                    st.rerun()
                else:
                    st.warning("That run has expired.")

# ═══════════════════════════════════════════════════════════════════════════
# MODE 1 — IDENTIFY
# ═══════════════════════════════════════════════════════════════════════════
def render_identify():
    # A ?rid=... link reopens a saved run — the entry point that makes results
    # shareable and citable rather than something you had to be present for.
    _url_rid = st.query_params.get("rid")
    if _url_rid and st.session_state.get("rid") != _url_rid:
        if _open_run(_url_rid):
            st.success(f"Opened saved run “{st.session_state['job_title_used']}”.")
        else:
            st.warning(f"That result link (rid `{_esc(str(_url_rid))}`) is unknown or has "
                       f"expired — runs are kept for {RESULT_TTL_H:.0f} hours.")
            st.query_params.clear()

    reg = _registry()
    owner = _owner()
    dbs = _list_databases(reg, owner)           # [(db_id, entry)] — built-in first
    if not dbs:
        # Should be unreachable (the built-in is re-seeded above), but never let a
        # storage problem take the whole page down with an IndexError.
        st.error("No reference database is available. Check that the shipped files "
                 "under data/ are present, then reload.")
        return
    sel_id, sel_entry = _selected_db(dbs)
    _p = sel_entry.get("paths", {})
    idx_path = _p.get("index", ""); thr_path = _p.get("thresholds", ""); map_path = _p.get("reporting_map", "")
    files_ok = all(os.path.exists(p) for p in (idx_path, thr_path, map_path))

    has_results = "results_df" in st.session_state
    if has_results:
        _render_run_strip()
    if has_results and not st.session_state.get("editing_input"):
        _render_results(st.session_state["results_df"])
        return

    run_clicked, fasta_content, _src_name, top_k = False, None, None, SEARCH_PRESETS[SEARCH_PRESET_DEFAULT]["top_k"]
    left, right = st.columns([3, 2], gap="large")
    with left:
        if not has_results:
            _local = "" if PUBLIC_MODE else " Your sequences are analysed on this computer."
            st.markdown(
                '<h1>Identify fungal ITS sequences</h1>'
                f'<p class="page-sub">Paste or upload ITS1–5.8S–ITS2 sequences in FASTA format.{_local}</p>'
                + (f'<p class="muted-sm">{_esc(NON_DEFAULT_RULE_NOTE)}</p>' if _non_default_decision_rule() else ''),
                unsafe_allow_html=True)
        _data_notice()
        pasted = st.text_area("Sequences", height=220, key="paste_fasta",
                              placeholder=">Sample_01\nATGCGATACTTGGTGTGAATTGCAGAATCCC...")
        uploaded = st.file_uploader("Upload FASTA file", type=["fasta", "fas", "fa", "txt"],
                                    key=f"fasta_upload_{st.session_state.get('upload_gen', 0)}",
                                    label_visibility="collapsed")
        st.markdown(f'<p class="muted-sm">Up to {MAX_QUERY_SEQS:,} sequences per run · either strand</p>',
                    unsafe_allow_html=True)
        upload_text = paste_text = None
        if uploaded:
            upload_text = uploaded.read().decode("utf-8", errors="replace")
            st.markdown(f'<p class="status-ok">✓ Loaded: {html.escape(uploaded.name)} '
                        f'({len(upload_text):,} bytes · {upload_text.count(">")} sequences)</p>',
                        unsafe_allow_html=True)
        if (pasted or "").strip():
            paste_text = pasted
        # Source precedence: an explicitly uploaded file wins over whatever text is
        # still in the paste box. Without this, a stale paste value (Streamlit keeps
        # text_area content across reruns) silently overrode a freshly uploaded
        # multi-FASTA file, so only the old pasted sequence was ever run.
        _sources = [("uploaded file", upload_text), ("pasted text", paste_text)]
        _present = [(name, txt) for name, txt in _sources if txt]
        if _present:
            _src_name, fasta_content = _present[0]
            if len(_present) > 1:
                _others = ", ".join(n for n, _ in _present[1:])
                st.info(f"Multiple inputs detected — using the **{_src_name}** and "
                        f"ignoring: {_others}. Clear it to switch source.")

        st.text_input("Run name (optional)", key="job_title", max_chars=120,
                      placeholder="taken from the first sequence if empty",
                      help="Names this run in your history and on the shared link.")

        # D84-14 V2 / D84-17 A5: one row, each button as wide as its label; Search settings beside Identify.
        with st.container(horizontal=True, gap="medium", vertical_alignment="center"):
            run_clicked = st.button("Identify", key="btn_run", type="primary")
            with st.popover("Search settings", type="tertiary", key="search_settings"):
                top_k = _search_settings()
            # B-start: the 16 sequences of examples/, only where the installation carries them (not in the
            # Docker image or the web bundle).
            if EXAMPLES_FASTA.is_file():
                st.button("Load the 16 example sequences", key="load_examples", type="tertiary",
                          on_click=_load_examples)

        # D84-17 A4: the reference in use is named in the top bar; choosing or managing it lives here, closed.
        with st.expander("Reference database", expanded=not files_ok):
            _ids = [db_id for db_id, _ in dbs]
            _names = {db_id: e["display_name"] for db_id, e in dbs}
            st.radio("Database", _ids, key="db_sel", format_func=lambda i: _names.get(i, i),
                     label_visibility="collapsed",
                     **({} if "db_sel" in st.session_state else {"index": _ids.index(sel_id)}))
            if not files_ok:      # the three file checks are shown only when one of them fails
                st.markdown(" ".join(
                    f'<span class="{"status-ok" if os.path.exists(path) else "status-err"}">'
                    f'{"✓" if os.path.exists(path) else "✗ missing:"} {label}</span>'
                    for label, path in [("Index", idx_path), ("Thresholds", thr_path), ("Map", map_path)]),
                    unsafe_allow_html=True)
            # Per-database controls: rename, download, delete. Only ever for the user's own databases — the
            # protected built-in ships with the app, so it offers no download and cannot be deleted.
            if not sel_entry.get("protected"):
                _render_manage_database(reg, owner, sel_id, sel_entry, files_ok)
    with right:
        st.markdown(_outcomes_html(), unsafe_allow_html=True)
        _render_recent_runs()

    # ── Process ──
    if run_clicked and fasta_content:
        if not files_ok:
            st.error("Database files not found for the selected database.")
        elif not _looks_like_fasta(fasta_content):
            st.error("Input does not look like FASTA — it must start with a '>' header line.")
        else:
            with st.spinner("Loading database…"):
                try:
                    queries = _parse_fasta_text(fasta_content)
                except Exception as e:
                    st.error(f"Cannot parse sequences: {e}")
                    queries = None
            if queries is not None:
                if not queries:
                    st.warning("No valid sequences found in input.")
                elif len(queries) > MAX_QUERY_SEQS:
                    # Each query is aligned against many references, so an
                    # unbounded multi-FASTA is a CPU-exhaustion vector (§5).
                    st.error(f"Too many sequences: {len(queries):,}. This instance accepts up "
                             f"to {MAX_QUERY_SEQS:,} per run — please split the file.")
                else:
                    try:
                        _res_df, _run_warnings = _identify_with_warnings(queries, idx_path, thr_path, map_path, top_k)
                    except DatabaseVerificationError as e:
                        st.error(f"Identify blocked — the selected database failed its "
                                 f"integrity check: {e}")
                        return
                    st.session_state["results_df"] = _res_df
                    st.session_state["last_input_text"] = fasta_content
                    st.session_state["input_source"] = "uploaded" if _src_name == "uploaded file" else "pasted"
                    st.session_state["run_warnings"] = _run_warnings
                    st.session_state["editing_input"] = False
                    st.session_state["level_filter"] = "all"
                    _reset_detail()
                    # Persist the run so it can be reopened or shared by URL, the
                    # way a BLAST RID works. Failure here must never lose results.
                    _title = (st.session_state.get("job_title") or "").strip() or _default_job_title(queries)
                    st.session_state["job_title_used"] = _title
                    st.session_state["opened_run_meta"] = {"top_k": top_k}
                    try:
                        _rid = db_results.new_rid()
                        db_results.save_run(
                            RESULTS_DIR, _rid, job_title=_title,
                            database=sel_entry["display_name"],
                            preset=st.session_state.get("search_preset", SEARCH_PRESET_DEFAULT),
                            top_k=top_k, engine=ENGINE_LABEL,
                            records=_res_df.to_dict(orient="records"))
                        st.session_state["rid"] = _rid
                        _remember_recent(_rid, _title, len(_res_df))
                        st.query_params["rid"] = _rid
                    except Exception as _e:
                        st.session_state["run_warnings"] = _run_warnings + [
                            f"Results are shown below but could not be saved for sharing: {_e}"]
                    st.rerun()
    elif run_clicked and not fasta_content:
        st.warning("Provide sequences first — upload a FASTA file or paste them in.")


def _identify_with_warnings(queries, idx_path, thr_path, map_path, top_k):
    """_identify, with its run-level warning kept for the run strip (the page is redrawn after a run)."""
    warns = [] if reporting_names_for(map_path) is not None else [NO_REPORTING_NAMES_WARNING]
    return _identify(queries, idx_path, thr_path, map_path, top_k, _BAND), warns


def _render_manage_database(reg, owner, sel_id, sel_entry, files_ok) -> None:
    st.markdown('<div class="section-label">Manage this database</div>', unsafe_allow_html=True)
    new_name = st.text_input("Display name", value=sel_entry["display_name"],
                             key=f"rn_{sel_id}", max_chars=80)
    mc1, mc2, _mc3 = st.columns([2, 2, 6])
    if mc1.button("Save name", key=f"save_{sel_id}"):
        ok_r, msg = reg.rename(sel_id, new_name, owner)
        if ok_r:
            st.success(f"Renamed to “{msg}”.")
        else:
            st.error(msg)
        st.rerun()
    if mc2.button("Delete", key=f"del_{sel_id}"):
        ok_d, msg = reg.delete(sel_id, owner)
        (st.success if ok_d else st.error)(msg)
        st.rerun()

    # Export → a portable .zip bundle (carry this DB across sessions).
    _ep = sel_entry.get("paths", {})
    _ref = _ep.get("ref_fasta")
    if files_ok and _ref and os.path.exists(_ref):
        try:
            _man = {"display_name": sel_entry["display_name"], "db_id": sel_id,
                    "k": (sel_entry.get("k")
                          or ENGINE._read_index_params(_ep["index"]).get("k")),
                    "n_seqs": sel_entry.get("n_seqs"),
                    "checksum": sel_entry.get("checksum"),
                    "created_at": sel_entry.get("created_at")}
            _zip = db_bundle.pack_bundle(
                _man, Path(_ref).read_bytes(),
                Path(_ep["reporting_map"]).read_bytes(),
                Path(_ep["thresholds"]).read_bytes())
            st.download_button(
                "Download database (.zip)", data=_zip,
                file_name=_safe_upload_name(sel_entry["display_name"], "database") + ".barcodeid.zip",
                mime="application/zip", key=f"exp_{sel_id}")
            st.caption("Re-upload this file next session to reuse without rebuilding.")
        except Exception as _e:
            st.caption(f"Export unavailable: {_e}")

# ═══════════════════════════════════════════════════════════════════════════
# LOAD A SAVED DATABASE  (first step for a returning user in a new session)
# ═══════════════════════════════════════════════════════════════════════════
def render_load_saved():
    """Re-import a database the user downloaded in an earlier session.

    Lives under Build Database, not next to the Identify selector: this is how a
    user *obtains* a database, the same category of action as building one —
    whereas the Identify selector only *chooses* among databases already present.
    """
    reg = _registry(); owner = _owner()
    st.markdown('<div class="section-label">Load a saved database</div>', unsafe_allow_html=True)
    st.markdown('<p class="muted-sm">Upload an <code>.barcodeid.zip</code> you downloaded from this '
                'tool earlier. '
                'The database then appears on the <b>Identify</b> page.</p>',
                unsafe_allow_html=True)
    _data_notice()

    _zin = st.file_uploader("Database bundle (.barcodeid.zip)", type=["zip"], key="db_zip_import")
    if _zin is None:
        st.markdown('<p class="muted-sm">Upload a .barcodeid.zip bundle to restore a database from a previous '
                    'session.</p>', unsafe_allow_html=True)
        return

    if st.button("Import database", key="btn_import_db", type="primary"):
        try:
            _zb = _zin.getvalue()
            _bun = db_bundle.read_bundle(_zb)            # format, member sizes, k (ValueError)
            _ref_bytes = _bun["ref_bytes"]
            _did = compute_db_id(_ref_bytes)
            _need = sum(len(_bun[_kb]) for _kb in ("ref_bytes", "map_bytes", "thr_bytes"))
            if _owner_usage_bytes(_registry(), owner) + _need > OWNER_QUOTA_MB * 1024 * 1024:
                raise ValueError(f"storage quota reached ({OWNER_QUOTA_MB:.0f} MB per user); delete a "
                                 f"database you no longer need, then import again")

            def _bi(ref_path, k):
                _run_engine_cmd(ENGINE.cmd_build_index,
                                SimpleNamespace(ref_fasta=ref_path, k=int(k),
                                                stride=1, stop=_STOPWORD_DF_FRAC, out=None))
            with _build_slot() as _slot:
                if not _slot:
                    st.warning("Server is busy with other builds — please try again shortly.")
                    _res = None
                else:
                    with st.spinner("Rebuilding index from the bundle (no calibration needed)…"):
                        _res = db_bundle.install_bundle(_zb, WORKSPACE / _did, _bi)
            if _res is not None:
                _files = ENGINE.resolve_ref_files(_res["ref_fasta"])
                if not os.path.exists(_files["index"]):
                    st.error("Index rebuild failed — check the reference in the bundle.")
                else:
                    # Auto-extract the database name: prefer the bundle's own
                    # manifest, else fall back to the uploaded file's name
                    # ("My_DB.barcodeid.zip" → "My_DB"), never leave it blank.
                    _disp = (_res["manifest"] or {}).get("display_name")
                    if not _disp:
                        _disp = re.sub(r"\.barcodeid$", "",
                                       os.path.splitext(_zin.name or "")[0]).strip()
                    _disp = _disp or "Imported database"
                    reg.register(_did, owner, _disp, {
                        "index": _files["index"], "thresholds": _res["thresholds"],
                        "reporting_map": _res["reporting_map"], "ref_fasta": _res["ref_fasta"],
                    }, k=(_res["manifest"] or {}).get("k"),
                       n_seqs=len(ENGINE.read_fasta(_res["ref_fasta"])),
                       checksum="sha256:" + sha256_hex(_ref_bytes))
                    st.success(f"Imported “{reg.get(_did)['display_name']}” — it is now "
                               f"selectable on the Identify page.")
        except ValueError as _e:
            st.error(f"Invalid bundle: {_e}")
        except Exception as _e:
            st.error(f"Import failed: {_e}")


# ═══════════════════════════════════════════════════════════════════════════
# MODE 2 — BUILD DATABASE (v2 training pipeline)
# ═══════════════════════════════════════════════════════════════════════════
def render_build():
    st.markdown('<h1>Build a reference database</h1>'
                '<p class="page-sub">From a reference FASTA to a calibrated database in five steps</p>',
                unsafe_allow_html=True)

    if not HAS_TRAINING:
        st.error("The build pipeline is not available in this installation.")
        return

    WORKSPACE.mkdir(exist_ok=True)

    # Both paths here produce a database; the user picks how they get one. For a
    # returning user in a new session, loading a saved bundle is the first step.
    st.markdown('<div class="section-label">Start from</div>', unsafe_allow_html=True)
    start_from = st.segmented_control(
        "Start from",
        ["Build a new database", "Load a saved database"],
        default="Build a new database",
        label_visibility="collapsed",
        key="build_src",
    ) or "Build a new database"

    if start_from == "Load a saved database":
        render_load_saved()
        return

    # ── Dataset selection ──
    st.markdown('<div class="section-label">Reference dataset</div>', unsafe_allow_html=True)
    _data_notice()
    st.markdown("""
    <p class='muted'>
    Provide a reference FASTA where headers follow
    <code>&gt;accession|Genus_species|strain</code>.
    </p>
    """, unsafe_allow_html=True)

    # The sentence above already gives the header format; the uploader's own label would repeat it (hidden, kept for
    # screen readers).
    up = st.file_uploader(
        "Reference FASTA",
        type=["fasta", "fas", "fa", "txt"], key="ref_up",
        label_visibility="collapsed")

    if up is not None:
        # Normalise away a UTF-8 BOM before hashing/storing, so a BOM copy and a
        # clean copy of the same reference dedupe to one db_id and the engine's
        # plain-utf-8 reader sees a real '>' header.
        data = db_maintenance.strip_bom_bytes(bytes(up.getbuffer()))
        _reg_u = _registry(); _own_u = _owner()
        _used = _owner_usage_bytes(_reg_u, _own_u)
        if not _looks_like_fasta(data[:4096].decode("utf-8", errors="replace")):
            st.error("That file does not look like FASTA (it must start with a '>' header line).")
        elif _used + len(data) > OWNER_QUOTA_MB * 1024 * 1024:
            st.error(f"Storage quota reached ({_used/1e6:.0f} MB of "
                     f"{OWNER_QUOTA_MB:.0f} MB used). Delete a database you no longer "
                     f"need — see “Manage this database” on the Identify page.")
        else:
            db_id = compute_db_id(data)                 # content-addressed → dedup (T1)
            ddir = WORKSPACE / db_id
            ddir.mkdir(parents=True, exist_ok=True)
            dst = ddir / _safe_upload_name(up.name)
            dst.write_bytes(data)
            st.session_state["train_ref"] = str(dst)
            st.session_state["train_db_id"] = db_id
            st.session_state["train_display"] = os.path.splitext(_safe_upload_name(up.name))[0]
            st.session_state.pop("train_ready", None)

    ref_path = st.session_state.get("train_ref")
    if not ref_path or not os.path.exists(ref_path):
        st.markdown('<p class="muted-sm">Upload a reference FASTA to begin building your database.</p>',
                    unsafe_allow_html=True)
        return

    base = ENGINE.get_ref_basename(ref_path)
    n_recs = len(ENGINE.read_fasta(ref_path))
    st.markdown(f'<p class="status-ok">✓ Reference: {os.path.basename(ref_path)} · {n_recs} sequences</p>',
                unsafe_allow_html=True)

    files = ENGINE.resolve_ref_files(ref_path)
    map_path = files["reporting_map"]

    # T1 build cache: an identical reference (same content id) was already built,
    # so its artifacts are present → the user can reuse without rebuilding.
    if all(os.path.exists(files[x]) for x in ("index", "thresholds", "reporting_map")):
        st.markdown('<p class="status-ok">This reference was already built — you can '
                    '<b>Activate</b> at the bottom without rebuilding (the steps below are optional).</p>',
                    unsafe_allow_html=True)

    st.markdown("<hr>", unsafe_allow_html=True)

    # ── STEP 1 — generate mapping ──
    st.markdown('<div class="step-head">1. Generate reporting map</div>',
                unsafe_allow_html=True)
    st.markdown('<p class="muted-sm">Parse FASTA headers into a taxonomy table. '
                'Fill the <b>complex</b> column for species complexes (name must end in <code>_cpx</code>).</p>',
                unsafe_allow_html=True)
    btn_label = "Regenerate mapping template" if os.path.exists(map_path) else "Generate mapping template"
    if st.button(btn_label, key="s1"):
        # Preserve any existing complex assignments across a regenerate.
        prev_cx = {}
        if os.path.exists(map_path):
            try:
                _old = pd.read_csv(map_path, dtype=str).fillna("")
                if "accession" in _old and "complex" in _old:
                    prev_cx = dict(zip(_old["accession"].str.strip(), _old["complex"].str.strip()))
            except Exception:
                prev_cx = {}
        log = _run_engine_cmd(ENGINE.cmd_generate_mapping,
                              SimpleNamespace(ref_fasta=ref_path, output=None))
        if prev_cx and os.path.exists(map_path):
            try:
                _new = pd.read_csv(map_path, dtype=str).fillna("")
                _new["complex"] = _new["accession"].str.strip().map(
                    lambda a: prev_cx.get(a, "")).fillna("")
                _new.to_csv(map_path, index=False, encoding="utf-8-sig")
            except Exception:
                pass
        _console_on_error(log)
    if os.path.exists(map_path):
        st.markdown('<p class="status-ok">✓ Mapping ready — edit the complex column below if needed</p>',
                    unsafe_allow_html=True)
        try:
            df_map = pd.read_csv(map_path, dtype=str).fillna("")
            edited = st.data_editor(df_map, width="stretch", height=240,
                                    key="map_editor", num_rows="fixed")
            if st.button("Save mapping", key="save_map"):
                edited.to_csv(map_path, index=False, encoding="utf-8-sig")
                st.success("Mapping saved.")
        except Exception as e:
            st.warning(f"Could not open mapping for editing: {e}")

    st.markdown("<hr>", unsafe_allow_html=True)

    # ── STEP 2 — build database (QC + validate) ──
    st.markdown('<div class="step-head">2. Validate &amp; quality-check</div>',
                unsafe_allow_html=True)
    st.markdown('<p class="muted-sm">Screen sequence length, N-content, GC, low complexity, '
                'duplicate accessions; validate that every complex has ≥ 2 species.</p>',
                unsafe_allow_html=True)
    if st.button("Run QC + validation", key="s2", disabled=not os.path.exists(map_path)):
        with _build_slot() as _slot:
            if not _slot:
                st.warning("Server is busy with other builds — please try again shortly.")
            else:
                log = _run_engine_cmd(ENGINE.cmd_build_database,
                                      SimpleNamespace(ref_fasta=ref_path, mapping=None))
                ok = "BUILD COMPLETE" in log
                if ok:
                    st.markdown('<p class="status-ok">✓ Database validated — ready to index</p>',
                                unsafe_allow_html=True)
                else:
                    st.markdown('<p class="status-err">✗ Validation failed — see console</p>',
                                unsafe_allow_html=True)
                _console_on_error(log)

    st.markdown("<hr>", unsafe_allow_html=True)

    # ── STEP 3 — find best k ──
    st.markdown('<div class="step-head">3. Optimize k-mer size '
                '<span class="muted-sm">(optional)</span></div>', unsafe_allow_html=True)
    kc1, kc2, kc3 = st.columns([3, 3, 4])
    k_min = kc1.number_input("k min", 6, 15, 7, key="kmin")
    k_max = kc2.number_input("k max", 6, 15, 10, key="kmax")
    opt_path = os.path.join(os.path.dirname(ref_path) or ".", f"{base}_kmer_optimization.json")
    if kc3.button("Find best k", key="s3", disabled=not os.path.exists(map_path)):
        with _build_slot() as _slot:
            if not _slot:
                st.warning("Server is busy with other builds — please try again shortly.")
            else:
                with st.spinner("Benchmarking k-mer sizes…"):
                    log = _run_engine_cmd(ENGINE.cmd_find_best_k,
                                          SimpleNamespace(ref_fasta=ref_path, mapping=None,
                                                          k_min=int(k_min), k_max=int(k_max)))
                if os.path.exists(opt_path):
                    try:
                        _best = int(json.load(open(opt_path, encoding="utf-8"))["best_k"])
                        st.session_state["best_k"] = _best
                        # Pre-fill step 4's k with the recommendation. Safe to set
                        # here: the "kuse" widget is created later in this run.
                        st.session_state["kuse"] = _best
                    except Exception:
                        pass
                _console_on_error(log)

    # Render the optimization result on EVERY rerun by reading it back from disk.
    # Streamlit reruns the whole script on any widget change, so results drawn
    # only inside the button branch vanished as soon as the user touched the k
    # input in step 4. The data was never lost — it just was not redrawn.
    if os.path.exists(opt_path):
        try:
            with open(opt_path, encoding="utf-8") as _fo:
                opt = json.load(_fo)
            rows = [{"k": int(_k), **_v} for _k, _v in opt["results"].items()]
            st.dataframe(pd.DataFrame(rows).sort_values("k"),
                         width="stretch", hide_index=True)
            st.markdown(f'<p class="status-ok">Recommended k = {opt["best_k"]}</p>',
                        unsafe_allow_html=True)
        except Exception as _e:
            st.caption(f"Could not read the k-optimization result: {_e}")

    st.markdown("<hr>", unsafe_allow_html=True)

    # ── STEP 4 — build index ──
    st.markdown('<div class="step-head">4. Build k-mer index</div>',
                unsafe_allow_html=True)
    # Seed the widget through session_state only. Passing `value=` *and* writing
    # session_state["kuse"] (step 3 pre-fills the recommendation) is the pattern
    # Streamlit warns about, and the two sources fight each other on rerun.
    st.session_state.setdefault("kuse", int(st.session_state.get("best_k", 9)))
    bc1, bc2 = st.columns([3, 7])
    k_use = bc1.number_input("k", 6, 15, key="kuse")
    if bc2.button("Build index", key="s4", disabled=not os.path.exists(map_path)):
        with _build_slot() as _slot:
            if not _slot:
                st.warning("Server is busy with other builds — please try again shortly.")
            else:
                with st.spinner("Building inverted index…"):
                    log = _run_engine_cmd(ENGINE.cmd_build_index,
                                          SimpleNamespace(ref_fasta=ref_path, k=int(k_use),
                                                          stride=1, stop=_STOPWORD_DF_FRAC, out=None))
                st.markdown('<p class="status-ok">✓ Index built</p>', unsafe_allow_html=True)
                _console_on_error(log)

    st.markdown("<hr>", unsafe_allow_html=True)

    # ── STEP 5 — calibrate ──
    st.markdown('<div class="step-head">5. Calibrate thresholds</div>',
                unsafe_allow_html=True)
    st.markdown('<p class="muted-sm">Calibrates the species and genus thresholds and the confidence curves '
                'from your reference. This is the longest step.</p>',
                unsafe_allow_html=True)
    _n_est = n_recs * _CALIB_SEC_PER_RECORD["quantile"] + n_recs * _CALIB_SEC_PER_RECORD["nn"]
    st.caption(f"Estimated time for {n_recs} records: "
               + (f"≈ {_n_est / 60:.0f} min." if _n_est >= 60 else "under 1 min."))
    if st.button("Calibrate", key="s5", disabled=not os.path.exists(map_path)):
        with _build_slot() as _slot:
            if not _slot:
                st.warning("Server is busy with other builds — please try again shortly.")
            else:
                with st.spinner("Calibrating thresholds (this is the longest step)…"):
                    log, _calib_mode = _calibrate_two_stage(ref_path, n_recs)
                if _calib_mode == "rc6":
                    st.warning(_RC6_ONLY_MESSAGE)
                elif _calib_mode == "failed":
                    st.error("Calibration failed — see the console output below.")
                thr_path = files["thresholds"]
                if os.path.exists(thr_path):
                    with open(thr_path) as _ftp:
                        thr = json.load(_ftp)
                    grows = []
                    for k, v in thr.items():
                        if k.startswith("genus:"):
                            grows.append({"genus": k.split(":", 1)[1],
                                          "tau_intra": v.get("tau_intraspecies"),
                                          "tau_inter": v.get("tau_interspecies"),
                                          "tau_out": v.get("tau_out_reject")})
                    if grows:
                        st.dataframe(pd.DataFrame(grows), width="stretch", hide_index=True)
                    st.markdown('<p class="status-ok">✓ Calibration complete — database ready '
                                f'({"default thresholds" if _calib_mode == "nn" else "fallback thresholds"})</p>',
                                unsafe_allow_html=True)
                with st.expander("Calibration log", expanded=(_calib_mode != "nn")):
                    _console(log)
                _console_on_error(log)

    st.markdown("<hr>", unsafe_allow_html=True)

    # ── Activate trained DB ──
    files = ENGINE.resolve_ref_files(ref_path)   # refresh (index name depends on k)
    ready = all(os.path.exists(files[x]) for x in ("index", "thresholds", "reporting_map"))
    st.markdown('<div class="section-label">Use this database</div>', unsafe_allow_html=True)
    if ready:
        st.markdown('<p class="status-ok">✓ All artifacts present (index · thresholds · mapping)</p>',
                    unsafe_allow_html=True)
        if st.button("Activate for Identify", key="activate", type="primary"):
            reg = _registry(); owner = _owner()
            _bytes = Path(ref_path).read_bytes()
            db_id = st.session_state.get("train_db_id") or compute_db_id(_bytes)
            display = st.session_state.get("train_display") or base
            try:
                k_used = ENGINE._read_index_params(files["index"]).get("k")
            except Exception:
                k_used = None
            reg.register(db_id, owner, display, {
                "index": files["index"], "thresholds": files["thresholds"],
                "reporting_map": files["reporting_map"], "ref_fasta": ref_path,
            }, k=k_used, n_seqs=n_recs, checksum="sha256:" + sha256_hex(_bytes))
            saved = reg.get(db_id)
            st.success(f"“{saved['display_name']}” is now selectable on the Identify page "
                       f"(rename it there anytime).")
    else:
        missing = [x for x in ("index", "thresholds", "reporting_map") if not os.path.exists(files[x])]
        st.markdown(f'<p class="status-warn">Complete the steps above. Still missing: {", ".join(missing)}</p>',
                    unsafe_allow_html=True)

# ═══════════════════════════════════════════════════════════════════════════
# RUN PATH  (streamlit run / AppTest execute this file as __main__)
# ═══════════════════════════════════════════════════════════════════════════
# D48-E7E8: `import app` (tests, tooling) must not sweep or write src/workspace/,
# so the workspace GC, the mode navigation and the router run only here.
if __name__ == "__main__":
    # Sweep stale, unreferenced build directories. Cheap on every run: the result is
    # cached for GC_INTERVAL_S, so the sweep itself only re-executes when that expires.
    _gc_periodic()

    # Widgets that are not drawn on a run lose their state (Streamlit drops it). The reference in use and the
    # search settings must survive a visit to another page, so their values are carried over as session state.
    for _k in KEEP_STATE:
        if _k in st.session_state:
            st.session_state[_k] = st.session_state[_k]

    # TOP BAR and ROUTER (D84-17: no sidebar)
    page = _render_top_bar()
    if page == "Build database":
        render_build()
    elif page == "About":
        render_about()
    else:
        render_identify()
