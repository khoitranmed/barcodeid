"""Pipeline commands and argparse CLI.

Pure move from barcodeid_engine.py (BL-5a): no logic changes. The historical entry
point `python barcodeid_engine.py ...` still works — the monolith is now a shim
that re-exports the public API and calls main() from here.
"""

import argparse
import csv
import gzip
import io
import json
import math
import os
import pickle
import random
import sys
import time
import warnings
from collections import Counter, defaultdict
from datetime import datetime
from itertools import combinations
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from barcodeid import RELEASE, VERSION
from barcodeid.config import (
    _env_float, _env_int, ABSOLUTE_GENUS_MAX, DEFAULT_STOPWORD_DF_FRAC,
    DEFAULT_IDENTIFY_TOP_K, DEFAULT_IDENTIFY_BAND, decision_rule,
    DECISION_RULE_HYBRID, DECISION_RULE_RC6,
)
from barcodeid.io_fasta import (
    read_fasta, read_queries_generic, write_jsonl, _json_sanitize,
    extract_accession, normalize_sample_id, genus_from_key,
    quantile_from_sorted, get_ref_basename, resolve_ref_files,
    thresholds_path_for, THRESHOLDS_MANIFEST_KEY_BY_RULE,
    manifest_path_for, read_manifest, write_manifest_entries, verify_manifest, ManifestError, _sha256_file,
    REPORTING_NAMES_MANIFEST_KEY, NO_REPORTING_NAMES_WARNING, reporting_names_path_for,
    read_reporting_names,
    atomic_write_text, atomic_write_json,
)
from barcodeid.kmer_index import (
    KmerIndex, load_index, save_index, _read_index_params,
)
from barcodeid.align import align_semiglobal_banded, k2p_from_pairwise
from barcodeid.metadata import (
    read_reporting_map, _is_type_strain, build_metadata,
    generate_reporting_map_template, extract_strain, parse_species_from_header,
)
from barcodeid.evaluate import (
    run_query, _sanitize_tau_out, _intra_quantile_for_genus, display_name_for,
)
from barcodeid.calibrate import (
    _partition_references, _finite_k2p_pair, _fit_isotonic_decreasing,
    _calib_predict, _expected_calibration_error, _calibration_cv_metrics,
    _build_calibration_artifact,
)
from barcodeid.qc import (
    check_sequence_quality, check_ref_quality, load_length_cap_exceptions,
)

def print_header(title: str):
    print()
    print("=" * 72)
    print(f"  {title}")
    print("=" * 72)
    print()

def print_section(title: str):
    print()
    print(f"── {title}")

def print_error(message: str):
    print()
    print("=" * 72)
    print("  ERROR")
    print("=" * 72)
    print()
    print(message)
    print()
    print("=" * 72)
    print()

def print_success(title: str, files: List[str], next_step: Optional[str] = None):
    print()
    print("=" * 72)
    print(f"  {title}")
    print("=" * 72)
    print()
    print("  Files created:")
    for f in files:
        print(f"    ✓ {f}")
    if next_step:
        print()
        print("  Next step:")
        print(f"    {next_step}")
    print()
    print("=" * 72)
    print()

# ═══════════════════════════════════════════════════════════════════════
# FILE LAYOUT HELPERS
# ═══════════════════════════════════════════════════════════════════════

# ═══════════════════════════════════════════════════════════════════════
# [J] PIPELINE COMMANDS
# ═══════════════════════════════════════════════════════════════════════

# ─── Command 1: generate-mapping ───

def cmd_generate_mapping(args):
    ref_fasta = args.ref_fasta
    output_dir = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    output_csv = args.output or os.path.join(output_dir, f"{base}_reporting_map.csv")
    
    print_header("GENERATE REPORTING MAP TEMPLATE")
    print(f"  Reference : {ref_fasta}")
    print(f"  Output    : {output_csv}")
    
    n_seq, n_sp, n_gen = generate_reporting_map_template(ref_fasta, output_csv)
    
    print_success("TEMPLATE CREATED", [output_csv],
                  "Open the CSV, fill in 'complex' column for species that belong to complexes,\n"
                  "    then run: python barcodeid_engine.py build-database " + ref_fasta)
    print(f"  Summary: {n_seq} sequences, {n_sp} species, {n_gen} genera")

# ─── Command 2: build-database ───

def cmd_build_database(args):
    ref_fasta = args.ref_fasta
    output_dir = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    mapping_path = args.mapping or os.path.join(output_dir, f"{base}_reporting_map.csv")
    quality_report = os.path.join(output_dir, f"{base}_quality_report.txt")
    summary_path = os.path.join(output_dir, f"{base}_database_summary.json")
    length_cap_exceptions_path = os.path.join(output_dir, f"{base}_length_cap_exceptions.csv")

    print_header("BUILD DATABASE")

    # Check mapping exists
    if not os.path.exists(mapping_path):
        print_error(f"Reporting map not found: {mapping_path}\n"
                    f"Run: python barcodeid_engine.py generate-mapping {ref_fasta}")
        return
    print(f"  ✓ Mapping: {mapping_path}")

    length_cap_exceptions = None
    if os.path.exists(length_cap_exceptions_path):
        length_cap_exceptions = load_length_cap_exceptions(length_cap_exceptions_path)
        print(f"  ✓ Length-cap exceptions: {length_cap_exceptions_path} "
              f"({len(length_cap_exceptions)} accession(s))")

    # QC sequences
    print_section("Quality check…")
    passed, results = check_ref_quality(ref_fasta, length_cap_exceptions=length_cap_exceptions)
    
    # Write quality report (buffered, then atomic write -- a step killed
    # mid-write must never leave a truncated report silently mistaken for
    # a complete one by the next pipeline invocation).
    buf = io.StringIO()
    f = buf
    f.write("=" * 72 + "\n")
    f.write("  REFERENCE FILE QUALITY REPORT\n")
    f.write("=" * 72 + "\n\n")
    f.write(f"File    : {ref_fasta}\n")
    f.write(f"Date    : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Version : {VERSION}\n")
    f.write(f"Sequences: {results['total_sequences']}\n\n")

    f.write("PRIORITY 1 (fatal):\n")
    if results['priority1_issues']:
        for iss in results['priority1_issues'][:20]:
            f.write(f"  ✗ {iss}\n")
        rem = len(results['priority1_issues']) - 20
        if rem > 0: f.write(f"  … and {rem} more\n")
    else:
        f.write("  ✓ All passed\n")
    f.write("\n")

    f.write("PRIORITY 2 (warnings):\n")
    if results['priority2_issues']:
        for iss in results['priority2_issues'][:20]:
            f.write(f"  ⚠ {iss}\n")
        rem = len(results['priority2_issues']) - 20
        if rem > 0: f.write(f"  … and {rem} more\n")
    else:
        f.write("  ✓ None\n")
    f.write("\n")

    st = results['sequence_stats']
    f.write("STATISTICS:\n")
    f.write(f"  Length range : {st['min_length']}–{st['max_length']} bp\n")
    f.write(f"  Mean length  : {st['mean_length']:.0f} bp\n")
    f.write(f"  Genera       : {len(results['unique_genera'])}\n")
    f.write(f"  Species      : {len(results['unique_species'])}\n\n")

    f.write("VERDICT: ")
    f.write("✓ Ready\n" if passed else "✗ Fix P1 issues first\n")
    f.write("=" * 72 + "\n")
    atomic_write_text(quality_report, buf.getvalue())

    if not passed:
        print(f"  ✗ FAILED — {len(results['priority1_issues'])} P1 issues")
        for iss in results['priority1_issues'][:5]:
            print(f"    {iss}")
        print(f"  See: {quality_report}")
        return
    
    p2 = len(results['priority2_issues'])
    print(f"  ✓ P1 passed{f', {p2} P2 warnings' if p2 else ''}")
    
    # Validate reporting map
    print_section("Validating reporting map…")
    rows = read_reporting_map(mapping_path)
    recs = read_fasta(ref_fasta)
    ref_accs = set(extract_accession(h) for h, _ in recs)
    map_accs = set((r["accession"] or "").strip() for r in rows)
    
    errors = []
    missing = ref_accs - map_accs
    if missing:
        errors.append(f"{len(missing)} FASTA accessions not in mapping: {list(missing)[:5]}")
    
    # Check genus coverage
    genus_species = defaultdict(set)
    for r in rows:
        g = (r.get("genus", "") or "").strip()
        sp = (r.get("binomial", "") or "").strip()
        if g and sp: genus_species[g].add(sp)
    
    for g, sps in genus_species.items():
        if len(sps) < 2:
            print(f"  ⚠ Genus {g} has only {len(sps)} species")
    
    # Check complex validity
    complex_species = defaultdict(set)
    # B1.1 (roadmap 2.3): optional per-row `complex_status` column. Only the
    # exact, case-sensitive string "pending" marks a complex as explicitly
    # awaiting expansion; every other non-empty value is treated as a typo
    # and hard-errors, same severity as a malformed "_cpx" suffix -- this
    # column has exactly one valid non-empty value, so anything else is a
    # mistake, not a second convention to support.
    complex_status_values = defaultdict(set)
    for r in rows:
        cx = (r.get("complex", "") or "").strip()
        sp = (r.get("binomial", "") or "").strip()
        if cx:
            if not cx.lower().endswith("_cpx"):
                errors.append(f"Complex name '{cx}' must end with '_cpx'")
            complex_species[cx].add(sp)
            status = (r.get("complex_status", "") or "").strip()
            if status:
                complex_status_values[cx].add(status)

    for cx, sps in complex_species.items():
        bad_values = complex_status_values.get(cx, set()) - {"pending"}
        if bad_values:
            errors.append(
                f"Complex '{cx}': complex_status must be exactly 'pending' "
                f"(case-sensitive) or left empty, got {sorted(bad_values)!r}")
            continue
        is_pending = "pending" in complex_status_values.get(cx, set())
        if len(sps) < 2:
            if is_pending:
                print(f"  ⚠ Complex '{cx}' has only {len(sps)} species "
                      f"(pending expansion, complex_status=pending) — will "
                      f"report at species/genus level only until a second "
                      f"species is added")
            else:
                errors.append(f"Complex '{cx}' has only {len(sps)} species (need ≥ 2)")
        elif is_pending:
            print(f"  ⚠ Complex '{cx}' has {len(sps)} species and is eligible "
                  f"to activate, but complex_status=pending is still set — "
                  f"remove the flag to enable complex-tier reporting")

    if errors:
        print("  ✗ Validation errors:")
        for e in errors:
            print(f"    {e}")
        return
    
    print(f"  ✓ {len(rows)} entries, {len(genus_species)} genera, {len(complex_species)} complexes")
    
    # Write summary
    summary = {
        "version": VERSION,
        "created_at": datetime.now().isoformat(),
        "ref_fasta": ref_fasta,
        "total_sequences": len(recs),
        "total_species": sum(len(sps) for sps in genus_species.values()),
        "total_genera": len(genus_species),
        "total_complexes": len(complex_species),
        "sequence_stats": {
            "min_length": results['sequence_stats']['min_length'],
            "max_length": results['sequence_stats']['max_length'],
            "mean_length": round(results['sequence_stats']['mean_length'], 1),
        }
    }
    atomic_write_json(summary_path, summary, indent=2)

    print_success("BUILD COMPLETE", [quality_report, summary_path],
                  f"python barcodeid_engine.py build-index {ref_fasta}")

# ─── Command 3: find-best-k ───

def _build_eval_ids(meta: Dict[str, dict]) -> List[str]:
    """Leave-one-out eval set for k-selection: only references whose species has
    >= 2 members, so a correct same-species neighbour actually EXISTS to retrieve.
    Singletons (self removed -> never answerable) carry no signal about k and would
    only add constant noise. The set is independent of k, giving a FIXED denominator
    so top-1 accuracy is comparable across k values."""
    counts = Counter(m.get("report_key") for m in meta.values() if m.get("report_key"))
    return [rid for rid, m in meta.items()
            if m.get("report_key") and counts[m["report_key"]] >= 2]

def _kmer_eval_at_k(recs: List[Tuple[str, str]], meta: Dict[str, dict],
                    eval_ids: List[str], k: int) -> Dict[str, int]:
    """Score leave-one-out retrieval at a single k over a FIXED eval set.

    A query that retrieves nothing (after removing itself) is a MISS, not a skip —
    it still counts in the denominator (len(eval_ids)). Returns raw counts so the
    caller divides by the constant len(eval_ids)."""
    ref_db = {rid: seq for rid, seq in recs}
    ki = KmerIndex(k=k, canonical=True, stride=1,
                   stopword_df_frac=DEFAULT_STOPWORD_DF_FRAC)
    ki.build(recs)
    top1 = top10 = empty = 0
    for rid in eval_ids:
        if rid not in ref_db or rid not in meta:
            continue
        truth = meta[rid]["report_key"]
        ranked = [(s, sc) for s, sc in ki.query(ref_db[rid], top_k=20) if s != rid]
        if not ranked:
            empty += 1            # answerable but un-retrieved == a miss
            continue
        if ranked[0][0] in meta and meta[ranked[0][0]]["report_key"] == truth:
            top1 += 1
        sp10 = {meta[s]["report_key"] for s, _ in ranked[:10] if s in meta}
        if truth in sp10:
            top10 += 1
    return {"top1_correct": top1, "top10_correct": top10,
            "n_empty_retrieval": empty, "num_unique_kmers": len(ki.df)}

def cmd_find_best_k(args):
    ref_fasta = args.ref_fasta
    mapping_path = args.mapping or resolve_ref_files(ref_fasta)["reporting_map"]
    output_dir = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    output_json = os.path.join(output_dir, f"{base}_kmer_optimization.json")
    
    print_header("FIND BEST K-MER SIZE")
    print(f"  Reference : {ref_fasta}")
    print(f"  Mapping   : {mapping_path}")
    
    recs = read_fasta(ref_fasta)
    ref_db = {rid: seq for rid, seq in recs}
    rows = read_reporting_map(mapping_path)
    meta = build_metadata(ref_db, rows)
    
    # FIXED eval set (answerable leave-one-out queries) so accuracy denominators
    # are identical across k. The old code skipped empty-retrieval sequences
    # without counting them, so `total` drifted with k and an accuracy "gain"
    # could be a pure denominator-shrink artifact (k_8 vs k_9 mis-ranking).
    eval_ids = _build_eval_ids(meta)
    if not eval_ids:
        warnings.warn("find-best-k: no species has >= 2 members; no answerable "
                      "queries. Falling back to all mapped records (results are "
                      "uninformative for k-selection).")
        eval_ids = [rid for rid in ref_db if rid in meta]
    N = max(1, len(eval_ids))

    k_range = list(range(args.k_min, args.k_max + 1))
    print(f"  Testing k : {k_range}")
    print(f"  Eval set  : {len(eval_ids)} answerable queries "
          f"(species with >= 2 members; fixed across k)")

    all_results = {}
    for k in k_range:
        print(f"\n  k={k}...", end="", flush=True)
        t0 = time.time()
        ev = _kmer_eval_at_k(recs, meta, eval_ids, k)
        elapsed = time.time() - t0
        all_results[k] = {
            "top1_accuracy": round(ev["top1_correct"] / N, 4),
            "top10_recall": round(ev["top10_correct"] / N, 4),
            "total_tested": len(eval_ids),          # constant across k (fair)
            "n_empty_retrieval": ev["n_empty_retrieval"],
            "num_unique_kmers": ev["num_unique_kmers"],
            "elapsed_sec": round(elapsed, 2),
        }
        print(f" top1={all_results[k]['top1_accuracy']:.4f}, "
              f"top10={all_results[k]['top10_recall']:.4f}, "
              f"empty={ev['n_empty_retrieval']}, {elapsed:.1f}s")
    
    best_k = max(all_results.items(), key=lambda x: (x[1]["top1_accuracy"], -x[0]))[0]
    
    output = {
        "version": VERSION,
        "best_k": best_k,
        "results": {str(k): v for k, v in all_results.items()},
    }
    atomic_write_json(output_json, output, indent=2)
    
    print(f"\n  ★ Recommended k = {best_k}")
    print_success("K-MER OPTIMIZATION COMPLETE", [output_json],
                  f"python barcodeid_engine.py build-index {ref_fasta} -k {best_k}")

# ─── Command 4: build-index ───

def cmd_build_index(args):
    ref_fasta = args.ref_fasta
    k = args.k
    output_dir = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    
    # Auto-detect k from find-best-k if available
    opt_path = os.path.join(output_dir, f"{base}_kmer_optimization.json")
    if k is None and os.path.exists(opt_path):
        with open(opt_path) as f:
            opt = json.load(f)
        k = opt.get("best_k", 9)
        print(f"  Auto-detected k={k} from {opt_path}")
    elif k is None:
        k = 9
    
    # BL-5b: build-index writes the v2 flat format only. Legacy .pkl.gz
    # indexes are still READ (load_index) but never produced anymore.
    index_path = args.out or os.path.join(output_dir, f"{base}_k{k}_index.barcodeid.npz")
    
    print_header("BUILD K-MER INDEX")
    print(f"  Reference : {ref_fasta}")
    print(f"  k         : {k}")
    print(f"  stride    : {args.stride}")
    print(f"  stopword  : {args.stop}")
    
    recs = read_fasta(ref_fasta)

    # M4: only index references that have a metadata row. Unmapped records can
    # never become candidates (run_query drops sid not in metadata) but would
    # otherwise occupy top-k retrieval slots and reduce recall for borderline
    # queries. Use --keep-unmapped to restore the old behaviour.
    if not getattr(args, "keep_unmapped", False):
        map_path = getattr(args, "mapping", None) or resolve_ref_files(ref_fasta)["reporting_map"]
        if os.path.exists(map_path):
            mapped = {(r.get("accession") or "").strip() for r in read_reporting_map(map_path)}
            kept = [(rid, seq) for rid, seq in recs if extract_accession(rid) in mapped]
            dropped = len(recs) - len(kept)
            if dropped:
                print(f"  ⚠ Skipping {dropped} unmapped record(s) "
                      f"(not in reporting_map). Use --keep-unmapped to keep them.")
            recs = kept
        else:
            print(f"  ⚠ reporting_map not found — indexing all records "
                  f"(cannot filter unmapped).")

    ki = KmerIndex(k=k, canonical=True, stride=args.stride, stopword_df_frac=args.stop)
    ki.build(recs)

    os.makedirs(os.path.dirname(index_path) or ".", exist_ok=True)
    save_index(index_path, ki, {rid: seq for rid, seq in recs})

    sz_mb = os.path.getsize(index_path) / (1024 * 1024)

    # Check reporting_map
    files_ref = resolve_ref_files(ref_fasta)
    if not os.path.exists(files_ref["reporting_map"]):
        print(f"  ⚠ Warning: reporting_map not found at {files_ref['reporting_map']}")

    # BL-1: manifest entries this command owns. index always exists (just
    # wrote it); ref_fasta/reporting_map are refreshed too so identify's
    # verification never trusts a stale hash for either — reporting_map is
    # included only if it actually exists (build-index can run without one).
    _manifest_entries = {"ref_fasta": ref_fasta, "index": index_path}
    if os.path.exists(files_ref["reporting_map"]):
        _manifest_entries["reporting_map"] = files_ref["reporting_map"]
    write_manifest_entries(ref_fasta, _manifest_entries)

    print_success("INDEX BUILT", [index_path],
                  f"python barcodeid_engine.py calibrate {ref_fasta}")
    print(f"  Sequences  : {len(recs)}")
    print(f"  Unique k-mers: {len(ki.df)}")
    print(f"  Index size : {sz_mb:.2f} MB")

# ─── Command 5: calibrate ───

def _parse_max_between_overrides(env_val: str) -> Dict[str, int]:
    """Parse ITS_MAX_BETWEEN_OVERRIDES="Genus=N,Genus2=N2" into a dict.

    Malformed entries are skipped with a warning rather than raising, so a
    typo in one genus doesn't abort calibration for every other genus.
    """
    overrides: Dict[str, int] = {}
    if not env_val:
        return overrides
    for part in env_val.split(","):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            warnings.warn(f"ITS_MAX_BETWEEN_OVERRIDES: skipping malformed entry {part!r} (expected Genus=N)")
            continue
        genus, _, val = part.partition("=")
        genus = genus.strip()
        try:
            overrides[genus] = int(val.strip())
        except ValueError:
            warnings.warn(f"ITS_MAX_BETWEEN_OVERRIDES: skipping non-integer value for {genus!r}: {val!r}")
    return overrides


#: Public (report-facing) note layer, rc9-fix (T3b): `<data dir>/public_notes.csv`
#: (columns binomial, public_note) sits next to the reference FASTA. It is a
#: PRESENTATION file: the engine's `complex_reporting_note` (curator text, internal
#: codes) is untouched in run_query()'s dict, but the CSV column `Complex_Note`, the
#: `identify --jsonl` field `complex_note` (D64-1) and the web
#: card show the public note of the called species (or the ITS-group members'
#: notes merged) and stay EMPTY when no public note exists — never the internal one.
PUBLIC_NOTES_BASENAME = "public_notes.csv"
PUBLIC_NOTE_SEP = " | "


def public_notes_path_for(ref_fasta: str) -> str:
    return os.path.join(os.path.dirname(ref_fasta) or ".", PUBLIC_NOTES_BASENAME)


def read_public_notes(path: str) -> Dict[str, str]:
    """{binomial: public_note}; {} when the file is absent (every note blank)."""
    if not path or not os.path.exists(path):
        return {}
    out: Dict[str, str] = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            b = (row.get("binomial") or "").strip()
            n = (row.get("public_note") or "").strip()
            if b and n:
                out[b] = n
    return out


def public_note_for(out: dict, notes: Dict[str, str]) -> str:
    """Public note for one run_query() result: the called species' note, or for an
    ITS-group call the members' notes merged (deduplicated, in member order)."""
    if not notes:
        return ""
    sg = out.get("species_group") or {}
    if sg.get("members"):
        seen: List[str] = []
        for m in sg["members"]:
            n = notes.get(m)
            if n and n not in seen:
                seen.append(n)
        return PUBLIC_NOTE_SEP.join(seen)
    sp = (out.get("species") or {}).get("identified") or ""
    return notes.get(sp, "")


def public_jsonl_record(sample: str, out: dict, notes: Dict[str, str]) -> dict:
    """D64-1: one `identify --jsonl` line. The run_query() dict minus the internal curator
    notes (`complex_reporting_note` at top level and in `species`, `species_group.note`),
    plus `complex_note` = public_note_for() -- the CSV Complex_Note / app ComplexNote text.
    `out` itself is not modified (run_query, the Python API, keeps the internal note)."""
    rec = {"sample": sample, **out}
    rec.pop("complex_reporting_note", None)
    if isinstance(rec.get("species"), dict):
        rec["species"] = {k: v for k, v in rec["species"].items() if k != "complex_reporting_note"}
    public = public_note_for(out, notes)
    if isinstance(rec.get("species_group"), dict):
        rec["species_group"] = {**rec["species_group"], "note": public}
    rec["complex_note"] = public
    return rec


#: `identify --thresholds` default. None means "the file the manifest chain
#: resolves next to --ref" (`resolve_ref_files(ref)["thresholds"]`), which follows
#: ITS_DECISION_RULE: `<ref>_thresholds.json` (nn) by default, `<ref>_thresholds_quantile.json`
#: under rc6. A path overrides only the thresholds file; the index and the
#: reporting map still come from the chain and are still manifest-verified.
DEFAULT_THRESHOLDS_PATH: Optional[str] = None

#: `calibrate --method` default (T1, rc9): nearest-neighbour thresholds, the
#: file the default (hybrid) decision rule reads. `quantile` stays selectable and
#: bit-for-bit rc6. Callers that build an args namespace without `method`
#: (app.py's Build Database tab) still get the quantile path -- see cmd_calibrate.
DEFAULT_CALIBRATE_METHOD = "nn"

#: The `default` block `--method nn` writes. Identical to the quantile path's defaults
#: so `evaluate.py` reads the same fallbacks; the per-genus entries are what actually
#: change. Kept as a module constant so the two paths cannot drift apart unnoticed.
_NN_DEFAULT_BLOCK = {
    "tau_intraspecies": 0.015, "tau_interspecies": 0.026,
    "tau_species_low": 0.015, "tau_species_high": 0.026,
    "tau_complex": 0.05, "tau_out_reject": 0.08, "tau_ood_reject": 0.08,
    "conf_species_high": 90.0, "conf_species_moderate": 75.0,
    "conf_complex_min": 70.0, "conf_genus_high": 75.0,
    "conf_genus_low": 60.0, "cryptic_gap_max": 15.0,
}


def _cmd_calibrate_nn(args, ref_fasta: str, mapping_path: str, thresholds_path: str,
                      ref_db: Dict[str, str], meta: Dict[str, dict]) -> int:
    """calibrate v3 (`--method nn`) — writes the same thresholds.json schema.

    Every key the quantile path writes is written here too, so `evaluate.py` needs no
    change: per-genus `tau_species_low/high` (plus the `tau_intraspecies`/
    `tau_interspecies` aliases rc6 also writes), `tau_out_reject` = `tau_ood_reject` =
    the capped genus radius, and per-complex `tau_complex`.

    Deliberately NOT read here (spec §0 and rc8_prompt_pack §4): `ITS_TAU_INTER_MAX`,
    `ITS_TAU_OUT_FLOOR`, `ITS_TAU_OUT_CAP`, `ITS_TAU_OUT_MARGIN_DELTA`. Under `nn` the
    radii come from the evidence, not from hand-set floors and caps. The single
    exception is `ABSOLUTE_GENUS_MAX`, applied inside `calibrate_nn.fit_hierarchy` as a
    safety invariant rather than a calibration knob (design invariant 9).

    `calibration` (isotonic) and `genus_coverage` are CARRIED OVER from the existing
    thresholds file rather than recomputed: this command only replaces the distance
    thresholds. Recalibrating the isotonic curves is S2's job.
    """
    from barcodeid import calibrate_nn as cnn

    output_dir = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    print(f"  Method    : nn (calibrate v3)")
    index_path = resolve_ref_files(ref_fasta).get("index")
    kmer_index = None
    if index_path and os.path.exists(index_path):
        kmer_index, _ = load_index(index_path)
    else:
        warnings.warn("no k-mer index next to the reference: d_gen cannot be computed, "
                      "so the genus tier falls back to the tier median")

    t0 = time.time()
    evidence = cnn.compute_nn_evidence(ref_db, meta, band=args.band,
                                       kmer_index=kmer_index, ref_fasta=ref_fasta)
    thresholds = cnn.fit_hierarchy(evidence, meta)
    pair_min = cnn.load_species_pair_minima(ref_fasta)
    states = cnn.resolvability(evidence, meta, thresholds, pair_min=pair_min)
    elapsed = time.time() - t0

    # The `calibration` (isotonic) and `genus_coverage` blocks are CARRIED, not
    # fitted here (rc9_protocol §2): the hybrid rule's steps 4-5 (rc6 isotonic +
    # abstain) read them. Source order (T2, since `--method quantile` writes its
    # own file): the quantile file next to the reference -- the block's origin --
    # then the canonical nn file, then the --out target itself. When the
    # quantile file is absent this is the rc9 behaviour unchanged.
    canonical = thresholds_path_for(ref_fasta, DECISION_RULE_HYBRID)
    quantile_file = thresholds_path_for(ref_fasta, DECISION_RULE_RC6)
    carry_source = thresholds_path
    if os.path.exists(quantile_file):
        carry_source = quantile_file
    elif (os.path.abspath(thresholds_path) != os.path.abspath(canonical)
            and os.path.exists(canonical)):
        carry_source = canonical
    previous = {}
    if os.path.exists(carry_source):
        try:
            with open(carry_source, "r", encoding="utf-8") as fh:
                previous = json.load(fh)
        except (OSError, ValueError):
            warnings.warn(f"could not read {carry_source}; the isotonic calibration "
                          f"and genus_coverage blocks will be absent from the new file")
    print(f"  Isotonic  : carried from {carry_source}"
          if "calibration" in previous else "  Isotonic  : none (no previous file)")

    thr = {"default": dict(_NN_DEFAULT_BLOCK)}
    thr["default"]["tau_abstain"] = _env_float("ITS_TAU_ABSTAIN", "0.5")
    ci = {}
    n_capped = 0
    for genus in sorted(thresholds["genus"]):
        v = thresholds["genus"][genus]
        lo = v["tau_species_low"]
        hi = v["tau_species_high"]
        out = v["tau_genus"]
        thr[f"genus:{genus}"] = {
            "tau_intraspecies": lo, "tau_interspecies": hi,
            "tau_species_low": lo, "tau_species_high": hi,
            "tau_out_reject": out, "tau_ood_reject": out,
        }
        ci[f"genus:{genus}"] = [v["ci_low"], v["ci_high"]]
        if v["genus_radius_capped"]:
            n_capped += 1
            thr[f"genus:{genus}"]["tau_genus_raw"] = v["tau_genus_raw"]
            thr[f"genus:{genus}"]["genus_radius_capped"] = True
        if v["raised_from"] is not None:
            thr[f"genus:{genus}"]["raised_from"] = v["raised_from"]
        # D48-E1: species radius inherited from the tier median / clamped to the cap;
        # D59-1: tau_species_low clamped to the species radius.
        for flag in ("species_radius_inherited", "species_radius_capped", "species_low_clamped"):
            if v.get(flag):
                thr[f"genus:{genus}"][flag] = True
    for cx in sorted(thresholds["complex"]):
        v = thresholds["complex"][cx]
        thr[f"complex:{cx}"] = {"tau_complex": v["tau_complex"]}
        if v["raised_from"] is not None:
            thr[f"complex:{cx}"]["raised_from"] = v["raised_from"]
    for sp in sorted(states):
        v = states[sp]
        thr[f"species:{sp}"] = {
            "state": v["state"], "single_reference": v["single_reference"],
            "n_records": v["n_records"], "n_congeners": v["n_congeners"],
            "n_within_radius": v["n_within_radius"],
            "nearest_confusable": v["nearest_confusable"],
        }

    thr["method"] = {
        "name": "nn", "spec": "calibrate_v3_engine_spec_2026-09-07",
        "amendments": ["2-a", "2-b", "2-c", "3-a"],
        "n_records": len(evidence), "n_genera": len(thresholds["genus"]),
        "n_complexes": len(thresholds["complex"]), "n_species": len(states),
        "n_genus_radius_capped": n_capped,
        "n_species_radius_capped": sum(bool(v.get("species_radius_capped"))
                                       for v in thresholds["genus"].values()),
        "n_species_radius_inherited": sum(bool(v.get("species_radius_inherited"))
                                          for v in thresholds["genus"].values()),
        "tier_median": thresholds["tier_median"],
    }
    # Amendment §2-b.1 removed pooling, so there is no kappa. The key is kept so the
    # schema is self-describing rather than silently missing a field rc6 readers expect.
    thr["kappa"] = None
    thr["lambda"] = thresholds["lambda"]
    thr["ci"] = ci
    for carried in ("calibration", "genus_coverage"):
        if carried in previous:
            thr[carried] = previous[carried]

    atomic_write_json(thresholds_path, thr, ensure_ascii=False, indent=2)
    # Write the manifest only when this really is the database's CANONICAL
    # thresholds file. With `--out` pointing elsewhere (a trial run, a two-run
    # comparison, a variant), writing it would make the manifest point at a
    # scratch file -- exactly the silent breakage invariant 8 exists to stop.
    if os.path.abspath(thresholds_path) == os.path.abspath(canonical):
        write_manifest_entries(ref_fasta, {
            "ref_fasta": ref_fasta, "reporting_map": mapping_path,
            THRESHOLDS_MANIFEST_KEY_BY_RULE[DECISION_RULE_HYBRID]: thresholds_path,
        })
    else:
        print(f"  Manifest  : skipped (--out is outside the canonical path {canonical})")
    print(f"  Records   : {len(evidence)}")
    print(f"  Genera    : {len(thresholds['genus'])} "
          f"({n_capped} at ABSOLUTE_GENUS_MAX)")
    print(f"  Complexes : {len(thresholds['complex'])}")
    print(f"  Species   : {len(states)}")
    print(f"  Elapsed   : {elapsed:.1f}s")
    print(f"  Written   : {thresholds_path}")
    return 0


def cmd_calibrate(args):
    random.seed(getattr(args, "seed", 0))
    # OPT-5.1a: per-genus override of --max-between, for genera where OPT-1's
    # sensitivity audit found the default 200-pair between-species sample
    # underestimates true between-species diversity (OPT-1 sensitivity audit,
    # 2026-08-28). Does not change the
    # global default (still 200) or any genus not named here.
    max_between_overrides = _parse_max_between_overrides(
        os.environ.get("ITS_MAX_BETWEEN_OVERRIDES", ""))
    ref_fasta = args.ref_fasta
    output_dir = os.path.dirname(ref_fasta) or "."
    base = get_ref_basename(ref_fasta)
    mapping_path = args.mapping or os.path.join(output_dir, f"{base}_reporting_map.csv")
    # T2: the default output follows the METHOD, mirroring what identify reads
    # (io_fasta.THRESHOLDS_SUFFIX_BY_RULE): nn -> <ref>_thresholds.json (hybrid
    # rule), quantile -> <ref>_thresholds_quantile.json (rc6 rule). Before this
    # both methods wrote <ref>_thresholds.json, so a plain `--method quantile`
    # silently replaced the shipped nn file.
    method = getattr(args, "method", "quantile")
    rule_for_method = DECISION_RULE_HYBRID if method == "nn" else DECISION_RULE_RC6
    canonical = thresholds_path_for(ref_fasta, rule_for_method)
    thresholds_path = args.out or canonical
    report_path = os.path.join(output_dir, f"{base}_calibration_report.txt")
    
    print_header("CALIBRATE THRESHOLDS")
    print(f"  Reference : {ref_fasta}")
    print(f"  Mapping   : {mapping_path}")
    
    rows = read_reporting_map(mapping_path)
    recs = read_fasta(ref_fasta)
    ref_db = {rid: seq for rid, seq in recs}
    meta = build_metadata(ref_db, rows)

    # S1.2: `--method nn` is a separate code path. The quantile path below is
    # untouched so `--method quantile` stays bit-for-bit identical to rc6.
    # T1: the CLI default is DEFAULT_CALIBRATE_METHOD (nn); a namespace WITHOUT
    # `method` (app.py Build Database) deliberately keeps quantile, because a
    # fresh database has no quantile file to carry the isotonic block from and
    # the nn path does not fit one itself (rc9_protocol §2).
    if getattr(args, "method", "quantile") == "nn":
        return _cmd_calibrate_nn(args, ref_fasta, mapping_path, thresholds_path,
                                 ref_db, meta)

    # Complex grouping keyed by complex_member_of (not report_level) so the
    # per-complex tau_complex calibration below actually runs. See
    # _partition_references for the bug it fixes.
    by_species_key, by_genus_species, by_complex_key = _partition_references(meta)

    # thresholds.json "default" block schema: calibrate writes the keys
    # below every run. Two more are read by evaluate.py but NOT written
    # here (B2.2, roadmap 5.1.2) -- they are optional hand-tuning knobs, not
    # something calibration derives, and default to their pre-B2.2 hardcoded
    # values when absent:
    #   complex_relaxed_multiplier (default 1.3) -- _evaluate_complex_level's
    #     "identified_relaxed" band width, as a multiple of tau_complex.
    #   genus_probable_multiplier  (default 1.2) -- _evaluate_genus_level's
    #     "probable" band width, as a multiple of tau_out.
    # A hand-edited thresholds.json may add either key under "default"; a
    # future calibrate run that doesn't preserve them will fall back to the
    # same defaults, not error.
    thr = {"default":{
        "tau_intraspecies": 0.015, "tau_interspecies": 0.026,
        "tau_species_low": 0.015, "tau_species_high": 0.026,
        "tau_complex": 0.05, "tau_out_reject": 0.08, "tau_ood_reject": 0.08,
        "conf_species_high": 90.0, "conf_species_moderate": 75.0,
        "conf_complex_min": 70.0, "conf_genus_high": 75.0,
        "conf_genus_low": 60.0, "cryptic_gap_max": 15.0,
        "tau_abstain": _env_float("ITS_TAU_ABSTAIN", "0.5")
    }}

    # Genus-level calibration report data
    genus_report_data = []
    applied_max_between_overrides: Dict[str, int] = {}

    for ge, sp_keys in by_genus_species.items():
        sp_keys = sorted(set(sp_keys))
        within = []; between = []
        
        for sk in sp_keys:
            ids = by_species_key.get(sk, [])
            pairs = list(combinations(ids, 2))
            random.shuffle(pairs)
            if args.max_within > 0 and len(pairs) > args.max_within: 
                pairs = pairs[:args.max_within]
            for a, b in pairs:
                d = _finite_k2p_pair(ref_db[a], ref_db[b], args.band)
                if d is not None: within.append(d)
                
        reps = {sk: by_species_key.get(sk, [])[:3] for sk in sp_keys}
        pairs = []
        for i, j in combinations(range(len(sp_keys)), 2):
            A, B = sp_keys[i], sp_keys[j]
            for a in reps[A]:
                for b in reps[B]:
                    pairs.append((a, b))
        random.shuffle(pairs)
        effective_max_between = max_between_overrides.get(ge, args.max_between)
        if ge in max_between_overrides:
            applied_max_between_overrides[ge] = effective_max_between
        if effective_max_between > 0 and len(pairs) > effective_max_between:
            pairs = pairs[:effective_max_between]
        for a, b in pairs:
            d = _finite_k2p_pair(ref_db[a], ref_db[b], args.band)
            if d is not None: between.append(d)

        lo = 0.015
        if within:
            w = sorted(within)
            lo = quantile_from_sorted(w, _intra_quantile_for_genus(ge, thr["default"]))

        hi = lo + 0.006
        if between:
            b = sorted(between)
            hi_raw = quantile_from_sorted(b, 0.02)
            min_gap = max(0.003, np.std(within) * 2 if within else 0.006)
            if hi_raw < lo + min_gap:
                warnings.warn(f"Genus {ge}: between-species overlap detected")
                hi_raw = lo + min_gap
            TAU_INTER_MAX = _env_float("ITS_TAU_INTER_MAX", "0.035")
            hi = min(hi_raw, TAU_INTER_MAX)
            if hi < hi_raw:
                warnings.warn(f"Genus {ge}: tau_interspecies HARD CAPPED to {TAU_INTER_MAX:.6f}")
            if hi < lo:
                warnings.warn(f"Genus {ge}: CRITICAL - tau_inter < tau_intra!")
                hi = lo + 0.003
            
        thr[f"genus:{ge}"] = {
            "tau_intraspecies": float(lo), "tau_interspecies": float(hi),
            "tau_species_low": float(lo), "tau_species_high": float(hi)
        }
        
        # tau_out calculation
        other_gen = [g for g in by_genus_species.keys() if g != ge]
        inter_vals = []
        for ge2 in other_gen:
            skA = sp_keys[:3]
            skB = (sorted(set(by_genus_species.get(ge2, [])))[:2]) if by_genus_species.get(ge2) else []
            for A in skA:
                idsA = by_species_key.get(A, [])[:2]
                for B in skB:
                    idsB = by_species_key.get(B, [])[:2]
                    for a in idsA:
                        for b in idsB:
                            d = _finite_k2p_pair(ref_db[a], ref_db[b], args.band)
                            if d is not None: inter_vals.append(d)
                                
        cap = _env_float("ITS_TAU_OUT_CAP", "0.12")
        floor = _env_float("ITS_TAU_OUT_FLOOR", "0.06")
        margin = _env_float("ITS_TAU_OUT_MARGIN_DELTA", "0.012")

        if inter_vals:
            inter_vals.sort()
            q05 = quantile_from_sorted(inter_vals, 0.05)
            tau_out_raw = max(hi + margin, q05)
            if tau_out_raw < floor:
                warnings.warn(f"Genus {ge}: tau_out below floor")
            if tau_out_raw > cap:
                warnings.warn(f"Genus {ge}: tau_out above cap")
            tau_out = min(cap, max(floor, tau_out_raw))
        else:
            tau_out = min(cap, max(floor, hi + margin))

        thr[f"genus:{ge}"]["tau_out_reject"] = float(tau_out)
        thr[f"genus:{ge}"]["tau_ood_reject"] = float(tau_out)
        
        separation = (between[0] - within[-1]) if (within and between) else float('nan')
        genus_report_data.append({
            "genus": ge, "tau_intra": lo, "tau_inter": hi, "tau_out": tau_out,
            "n_intra": len(within), "n_inter": len(between),
            "separation": separation
        })
        
        print(f"  {ge:20s} intra={lo:.4f} inter={hi:.4f} out={tau_out:.3f} "
              f"(n_intra={len(within)}, n_inter={len(between)})")

    # Complex thresholds
    complex_report_data = []
    for cx_key, fids in by_complex_key.items():
        sp_groups = defaultdict(list)
        for rid in fids:
            sp_groups[meta[rid]["species"]].append(rid)
        sps = [sp for sp, ids in sp_groups.items() if ids]
        vals = []
        if len(sps) >= 2:
            pairs = []
            for i, j in combinations(range(len(sps)), 2):
                for a in sp_groups[sps[i]][:3]:
                    for b in sp_groups[sps[j]][:3]:
                        pairs.append((a, b))
            random.shuffle(pairs)
            if args.max_complex > 0 and len(pairs) > args.max_complex: 
                pairs = pairs[:args.max_complex]
            for a, b in pairs:
                d = _finite_k2p_pair(ref_db[a], ref_db[b], args.band)
                if d is not None: vals.append(d)

        if vals:
            vals_sorted = sorted(vals)
            q05 = quantile_from_sorted(vals_sorted, 0.05)
            ge_of_cx = genus_from_key(cx_key)
            gentry = thr.get(f"genus:{ge_of_cx}", thr["default"])
            gh = gentry.get("tau_interspecies", gentry.get("tau_species_high"))
            tau_cx = float(max(q05, gh))
            thr[f"complex:{cx_key}"] = {"tau_complex": tau_cx}
            note = ""
        else:
            tau_cx = float('nan')
            note = "no pairs"
        
        complex_report_data.append({
            "complex": cx_key, "tau_complex": tau_cx,
            "n_pairs": len(vals), "note": note
        })

    # ── Confidence calibration (leave-one-out → isotonic P(correct)) ──
    # Replaces the old unused "reliability" table. We collect (level, genus,
    # d_min, correct) for every reference under leave-one-out and fit an
    # isotonic curve per level (+ per genus when dense enough). The LOO retriever
    # mirrors the deployed index's k / stride / stopword fraction (not hardcoded
    # defaults) so the calibration evidence matches what identify will actually
    # retrieve.
    loo_k, loo_stride, loo_stop = 9, 1, DEFAULT_STOPWORD_DF_FRAC
    try:
        _idx_path = resolve_ref_files(ref_fasta)["index"]
        if os.path.exists(_idx_path):
            _p = _read_index_params(_idx_path)
            loo_k, loo_stride, loo_stop = _p["k"], _p["stride"], _p["stop"]
    except Exception:
        loo_k, loo_stride, loo_stop = 9, 1, DEFAULT_STOPWORD_DF_FRAC

    ki_tmp = KmerIndex(k=loo_k, canonical=True, stride=loo_stride, stopword_df_frac=loo_stop)
    # Mirror the deployed index's MEMBERSHIP too, not just its parameters:
    # cmd_build_index (M4) drops records absent from the reporting_map, so the
    # LOO index must exclude them as well or calibration evidence is collected
    # against candidates identify can never retrieve. meta is already the
    # intersection of ref_db × mapping.
    _n_loo_excluded = sum(1 for rid in ref_db.keys() if rid not in meta)
    if _n_loo_excluded:
        print(f"  LOO index: excluding {_n_loo_excluded} unmapped record(s) "
              f"to mirror the deployed index (M4).")
    ki_tmp.build([(rid, ref_db[rid]) for rid in ref_db.keys() if rid in meta])

    def _truth_key_of(rid):
        m = meta.get(rid, {})
        lvl = m.get("report_level"); key = m.get("report_key")
        ge = m.get("genus_from_key") or m.get("genus")
        return lvl, key, ge

    print_section(f"Confidence calibration (leave-one-out, k={loo_k})…")
    n_total = len(ref_db)
    n_done = 0
    calib_points = []   # list of (level, genus, d_min, correct)
    for rid in ref_db.keys():
        lvl_t, key_t, ge_t = _truth_key_of(rid)
        if not key_t or not ge_t: continue

        ranked = ki_tmp.query(ref_db[rid], top_k=60)
        ranked = [(sid, sc) for (sid, sc) in ranked if sid != rid and sid in ref_db]

        bykey = defaultdict(list)
        for sid, sc in ranked:
            m2 = meta.get(sid)
            if not m2: continue
            key = m2.get("report_key")
            gen = m2.get("genus_from_key") or m2.get("genus")
            if not key or not gen: continue
            bykey[key].append(sid)

        cand = []
        # Speed: align only the top retrieval species (insertion order == score
        # order); the nearest species and its runner-up are virtually always
        # among them, so d_min for the calibration point is unaffected.
        loo_max_sp = _env_int("ITS_LOO_MAXSPECIES", "12")
        for k, ids in list(bykey.items())[:loo_max_sp]:
            ids = ids[:3]
            dists = []
            for sid in ids:
                d = _finite_k2p_pair(ref_db[rid], ref_db[sid], args.band)  # H1: adaptive band
                if d is not None: dists.append(d)
            if dists:
                m2 = meta[ids[0]]; ge_k = m2["genus_from_key"] or m2["genus"]
                cand.append((k, ge_k, min(dists), m2.get("complex_member_of")))

        if not cand: continue

        cand.sort(key=lambda x: x[2])
        best_k, best_ge, d_min, _ = cand[0]
        truth_cx = meta[rid].get("complex_member_of")

        # Genus + species points for EVERY query (full distance range, incl. misses).
        calib_points.append(("genus", best_ge, d_min, 1 if best_ge == ge_t else 0))
        calib_points.append(("species", best_ge, d_min, 1 if best_k == key_t else 0))
        # Genus NEGATIVE: the nearest candidate from a DIFFERENT genus, recorded as
        # an incorrect genus assignment at its own distance.
        #
        # Without this the genus curve has no negative evidence at all. Under
        # leave-one-out every reference's nearest species lies in its own genus, so
        # every genus point above carries label 1, and isotonic regression on a
        # single-class sample can only return the constant 1.0 — a curve that says
        # "100% correct at any distance". That is not calibration, and it silently
        # disables the abstain gate at genus level, which is exactly where a wrong
        # answer means an out-of-distribution organism being confidently assigned to
        # a genus that happens to be in the database.
        #
        # The point is keyed by the genus that WOULD have been predicted, matching
        # how the positives are keyed (by the predicted genus), so the per-genus
        # curves stay consistent.
        #
        # Deliberately NOT sourced from the cross-genus pairs sampled for tau_out:
        # those are arbitrary species-to-species pairs, whose distance distribution
        # is not the one the decision rule actually faces. The nearest out-of-genus
        # neighbour is, so it is the only negative that calibrates the real decision.
        _other = min((c for c in cand if c[1] != ge_t),
                     key=lambda x: x[2], default=None)
        if _other is not None:
            calib_points.append(("genus", _other[1], _other[2], 0))
        # Complex point from the nearest complex-bearing candidate (report_level is
        # always "species", so complex membership comes from metadata, not the
        # decision level). Correct iff that complex matches the query's true complex.
        cx_cands = sorted([(c[2], c[1], c[3]) for c in cand if c[3]], key=lambda x: x[0])
        if cx_cands:
            d_cx, ge_cx, cx_name = cx_cands[0]
            calib_points.append(("complex", ge_cx, d_cx, 1 if cx_name == truth_cx else 0))

        n_done += 1
        if n_done % 50 == 0:
            print(f"\r  {n_done}/{n_total}...", end="", flush=True)

    print(f"\r  {n_done}/{n_total} done")

    calib_n_min = _env_int("ITS_CALIB_NMIN", "50")
    calib_folds = _env_int("ITS_CALIB_FOLDS", "5")
    thr["calibration"] = _build_calibration_artifact(
        calib_points, k_used=loo_k, n_min=calib_n_min, cv_folds=calib_folds)

    # OPT-5.1a: self-describing record of which max_between overrides were
    # actually applied (a genus named in ITS_MAX_BETWEEN_OVERRIDES that never
    # appears in this DB is recorded separately as "unmatched", not silently
    # dropped -- helps catch a typo in the env var at review time).
    unmatched_overrides = sorted(set(max_between_overrides) - set(applied_max_between_overrides))
    thr["max_between_overrides"] = {
        "default": args.max_between,
        "applied": applied_max_between_overrides,
        "unmatched": unmatched_overrides,
    }
    if unmatched_overrides:
        warnings.warn(f"ITS_MAX_BETWEEN_OVERRIDES: genus/genera not found in this DB: "
                       f"{unmatched_overrides}")

    atomic_write_json(thresholds_path, thr, ensure_ascii=False, indent=2)

    # BL-1: manifest entries this command owns -- under the key the rc6 rule
    # verifies (thresholds_quantile), and only when this IS the canonical file
    # (same guard as the nn path: an `--out` elsewhere must not point the
    # manifest at a scratch file).
    if os.path.abspath(thresholds_path) == os.path.abspath(canonical):
        write_manifest_entries(ref_fasta, {
            "ref_fasta": ref_fasta,
            "reporting_map": mapping_path,
            THRESHOLDS_MANIFEST_KEY_BY_RULE[DECISION_RULE_RC6]: thresholds_path,
        })
    else:
        print(f"  Manifest  : skipped (--out is outside the canonical path {canonical})")

    # Write human-readable report (buffered, then atomic write -- see
    # atomic_write_text docstring).
    buf = io.StringIO()
    f = buf
    f.write("═" * 60 + "\n")
    f.write("  THRESHOLD CALIBRATION REPORT\n")
    f.write("═" * 60 + "\n\n")
    f.write(f"Date    : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Version : {VERSION}\n\n")
    
    f.write("GENUS-LEVEL THRESHOLDS\n")
    f.write("─" * 60 + "\n")
    f.write(f"{'Genus':20s} {'tau_intra':>10s} {'tau_inter':>10s} {'tau_out':>8s} "
            f"{'n_intra':>8s} {'n_inter':>8s} {'separation':>11s}\n")
    for gd in sorted(genus_report_data, key=lambda x: x["genus"]):
        sep_str = f"{gd['separation']:.4f}" if math.isfinite(gd['separation']) else "N/A"
        f.write(f"{gd['genus']:20s} {gd['tau_intra']:10.4f} {gd['tau_inter']:10.4f} "
                f"{gd['tau_out']:8.3f} {gd['n_intra']:8d} {gd['n_inter']:8d} {sep_str:>11s}\n")
    
    if complex_report_data:
        f.write("\nCOMPLEX-LEVEL THRESHOLDS\n")
        f.write("─" * 60 + "\n")
        f.write(f"{'Complex':35s} {'tau_complex':>12s} {'n_pairs':>8s} {'note':>10s}\n")
        for cd in sorted(complex_report_data, key=lambda x: x["complex"]):
            tc = f"{cd['tau_complex']:.4f}" if math.isfinite(cd['tau_complex']) else "N/A"
            f.write(f"{cd['complex']:35s} {tc:>12s} {cd['n_pairs']:8d} {cd['note']:>10s}\n")
    
    calib = thr.get("calibration", {})
    if calib:
        f.write("\nCONFIDENCE CALIBRATION (isotonic, leave-one-out)\n")
        f.write("─" * 60 + "\n")
        f.write(f"LOO retriever k = {calib.get('k_used')}  |  "
                f"per-genus min samples = {calib.get('n_min')}\n")
        f.write(f"{'Level':12s} {'n':>7s} {'ECE_cv':>9s} {'Brier_cv':>9s}\n")
        for lv in ("species", "complex", "genus"):
            m = calib.get("metrics", {}).get(lv)
            if not m:
                continue
            ece = f"{m['ece_cv']:.4f}" if math.isfinite(m.get('ece_cv', float('nan'))) else "N/A"
            br = f"{m['brier_cv']:.4f}" if math.isfinite(m.get('brier_cv', float('nan'))) else "N/A"
            f.write(f"{lv:12s} {m.get('n', 0):7d} {ece:>9s} {br:>9s}\n")
        degen = {k: v["degenerate"] for k, v in calib.get("levels", {}).items()
                 if v.get("degenerate")}
        degen.update({k: v["degenerate"] for k, v in calib.get("per_genus", {}).items()
                      if v.get("degenerate")})
        if degen:
            f.write("\nDEGENERATE CURVES (excluded from the abstain gate)\n")
            for k, reason in sorted(degen.items()):
                f.write(f"  ! {k}: {reason}\n")
            f.write("  A degenerate curve returns the same probability at every\n"
                    "  distance. Note it also scores ECE=0 and Brier=0, which looks\n"
                    "  like perfect calibration but means the opposite.\n")
        pg = calib.get("per_genus", {})
        if pg:
            f.write(f"\nPer-genus curves: {', '.join(sorted(pg.keys()))}\n")
        f.write("\nNote: ECE_cv is 5-fold cross-validated (lower = better "
                "calibrated; 0 = stated confidence matches observed accuracy).\n")

    f.write("\n" + "═" * 60 + "\n")
    atomic_write_text(report_path, buf.getvalue())

    print_success("CALIBRATION COMPLETE", [thresholds_path, report_path],
                  f"python barcodeid_engine.py identify query.fasta --ref {ref_fasta}")

# ─── Command 6: identify ───

def _legacy_guard(index_path: str, thresholds_path: str, reporting_map_path: str, chain_ref: str) -> None:
    """D65-3: --legacy-v1-paths fails closed. Every legacy file must exist (the shipped
    data/reporting_map.csv was removed), and when `chain_ref` has a manifest the legacy map
    must have the sha of its reporting_map entry -- the legacy layout never pairs the
    shipped reference with another map. An unreadable manifest stops as well."""
    missing = [p for p in (index_path, thresholds_path, reporting_map_path) if not os.path.exists(p)]
    if missing:
        print_error(f"--legacy-v1-paths: {', '.join(missing)} not found. The pre-manifest v1 layout is "
                    f"not shipped (data/reporting_map.csv was removed); run identify without "
                    f"--legacy-v1-paths to use the manifest chain of data/ref.fasta.")
        sys.exit(2)
    if not os.path.exists(chain_ref):
        return
    try:
        chain = read_manifest(chain_ref)
    except ManifestError as e:
        print_error(f"--legacy-v1-paths: {e} — refusing to run next to an unreadable manifest.")
        sys.exit(2)
    entry = (chain or {}).get("reporting_map")
    if isinstance(entry, dict) and _sha256_file(reporting_map_path) != entry.get("sha256"):
        print_error(f"--legacy-v1-paths: {reporting_map_path} sha256 {_sha256_file(reporting_map_path)[:12]} "
                    f"differs from the reporting_map of the {chain_ref} manifest "
                    f"({str(entry.get('sha256'))[:12]}); refusing to pair this reference with another map.")
        sys.exit(2)


def cmd_identify(args):
    """Identify command — wraps v1 run_query logic."""
    query_path = args.query

    # B0.1: --ref not given used to silently fall back to a pre-manifest v1
    # layout (index/kmer_index.pkl.gz, models/thresholds.json,
    # data/reporting_map.csv) that is never hashed against a manifest --
    # identify with no flags at all ran on whatever sat in those three spots,
    # unverified, forever. The default is now the SAME manifest-chain
    # resolution as an explicit `--ref data/ref.fasta` would give: no silent
    # swap to a different (and possibly stale) artifact set based on whether
    # a flag was typed. The old flat layout is only reachable at all via
    # --legacy-v1-paths, opt-in and warned, and it never goes through
    # manifest verification (it predates the manifest by construction).
    use_legacy_v1 = getattr(args, "legacy_v1_paths", False)
    if use_legacy_v1:
        print(f"  ⚠ WARNING: --legacy-v1-paths set; using pre-manifest v1 "
              f"default paths (index/kmer_index.pkl.gz, models/thresholds.json, "
              f"data/reporting_map.csv) — not manifest-verified.")
        index_path = "index/kmer_index.pkl.gz"
        thresholds_path = "models/thresholds.json"
        reporting_map_path = "data/reporting_map.csv"
        thresholds_manifest_key = "thresholds"
        _legacy_guard(index_path, thresholds_path, reporting_map_path, args.ref or "data/ref.fasta")
    else:
        args.ref = args.ref or "data/ref.fasta"
        files = resolve_ref_files(args.ref)
        index_path = files["index"]
        # T1: which thresholds file (nn vs quantile) and which manifest entry
        # hashes it follow ITS_DECISION_RULE (io_fasta.THRESHOLDS_SUFFIX_BY_RULE).
        thresholds_path = files["thresholds"]
        thresholds_manifest_key = files["thresholds_manifest_key"]
        reporting_map_path = files["reporting_map"]
    # rc9: an explicit thresholds file (e.g. ref_thresholds_rc9.json) replaces
    # only the thresholds path. The manifest names the canonical file, so the
    # override is excluded from hash verification and announced instead.
    thresholds_override = getattr(args, "thresholds", DEFAULT_THRESHOLDS_PATH)
    if thresholds_override:
        thresholds_path = thresholds_override

    topk = args.top_k
    band = args.band
    reps_env = _env_int("ITS_REPS", "3")
    minretr_env = _env_float("ITS_MIN_RETR", "0")
    
    base = os.path.splitext(os.path.basename(query_path))[0]
    out_dir = args.output_dir or "result"
    os.makedirs(out_dir, exist_ok=True)
    out_csv = os.path.join(out_dir, f"{base}_result.csv")
    log_path = os.path.join(out_dir, f"{base}_run.log")
    stats_path = os.path.join(out_dir, f"{base}_stats.json")
    # BL-4: optional detailed per-query JSONL (off by default; CSV stays the
    # primary output). One line per query = the run_query() dict, plus one
    # additional key "sample" (normalized input id); D64-1: the internal curator
    # notes are replaced by the public "complex_note" (public_jsonl_record) — approved deviation:
    # error records from run_query may lack query_id, and without "sample"
    # they could not be traced back to their input row.
    out_jsonl = os.path.join(out_dir, f"{base}_result.jsonl")
    jsonl_rows = [] if getattr(args, "jsonl", False) else None
    
    print_header("IDENTIFY SEQUENCES")
    print(f"  Query      : {query_path}")
    print(f"  Index      : {index_path}")
    print(f"  Thresholds : {thresholds_path}"
          + ("  (--thresholds override; not manifest-verified)" if thresholds_override else ""))
    print(f"  Mapping    : {reporting_map_path}")
    print(f"  Rule       : {decision_rule()}  (ITS_DECISION_RULE; unset = hybrid)")
    public_notes = read_public_notes(public_notes_path_for(
        reporting_map_path if use_legacy_v1 else args.ref))
    print(f"  Notes      : {len(public_notes)} public notes"
          + ("" if public_notes else " (no public_notes.csv — Complex_Note left empty)"))

    # BL-1: manifest verification — BEFORE any artifact is opened, read, or
    # unpickled (a hash check only ever reads raw bytes; load_index below is
    # the one operation that parses/executes file content, so it must not
    # run until every hash has cleared). Skipped only for the explicit,
    # opt-in --legacy-v1-paths escape hatch (B0.1) — args.ref is now always
    # set to a real fasta path (given or defaulted), so this used to gate on
    # args.ref truthiness; gate on the legacy flag instead, since that
    # truthiness no longer means what it used to.
    manifest = None
    if not use_legacy_v1:
        no_verify = getattr(args, "no_verify", False)
        try:
            manifest = read_manifest(args.ref)
        except ManifestError as e:
            print_error(f"{e} — refusing to run with an unreadable manifest "
                        f"(fail-closed). Rebuild it with build-index + calibrate.")
            sys.exit(2)
        if manifest is None:
            print(f"  ⚠ WARNING: no manifest for {args.ref} — "
                  f"running with unverified artifacts")
        elif no_verify:
            print(f"  ⚠ WARNING: --no-verify set; skipping manifest "
                  f"verification for {args.ref}")
        else:
            # The manifest names the SPECIFIC index file build-index wrote;
            # resolve_ref_files instead picks by mtime, so a stale extra
            # index sitting next to a fresher one could silently diverge
            # from what was calibrated against. Catch that before hashing.
            manifest_index_entry = manifest.get("index")
            manifest_index_name = (manifest_index_entry or {}).get("path")
            resolved_index_name = os.path.basename(index_path)
            if manifest_index_name and manifest_index_name != resolved_index_name:
                print_error(
                    f"Manifest names index '{manifest_index_name}' but the "
                    f"resolved index is '{resolved_index_name}' — refusing "
                    f"to guess which one is current. Rebuild the index, "
                    f"remove the stale one, or pass --no-verify to override.")
                sys.exit(2)

            to_verify = {
                "ref_fasta": args.ref,
                "reporting_map": reporting_map_path,
                thresholds_manifest_key: thresholds_path,
                "index": index_path,
            }
            if thresholds_override:
                to_verify.pop(thresholds_manifest_key)
            # D48-N1: a declared names table is verified like every other artifact.
            if REPORTING_NAMES_MANIFEST_KEY in manifest:
                to_verify[REPORTING_NAMES_MANIFEST_KEY] = reporting_names_path_for(args.ref)
            problems = verify_manifest(manifest, to_verify)
            if problems:
                print_error("Manifest verification FAILED:\n  " +
                            "\n  ".join(problems))
                sys.exit(2)

    # Load resources (BL-5b: format-aware loader; legacy pickle still accepted)
    try:
        ki, ref_db = load_index(index_path)
    except SystemExit:
        raise
    except Exception as e:
        print_error(f"Cannot load index: {index_path} ({e})"); sys.exit(2)

    try:
        rows = read_reporting_map(reporting_map_path)
    except Exception as e:
        print_error(f"Cannot read reporting_map: {reporting_map_path} ({e})"); sys.exit(2)

    try:
        with open(thresholds_path, 'r', encoding='utf-8') as _ftj:
            thr = json.load(_ftj)
    except Exception as e:
        print_error(f"Cannot read thresholds: {thresholds_path} ({e})"); sys.exit(2)

    meta = build_metadata(ref_db, rows)

    # D48-N1: names table declared in the manifest -> required (fail-closed);
    # not declared -> plain names and ONE run-level warning (stderr + run log),
    # never a per-query field.
    reporting_names = None
    names_warning = None
    if manifest and REPORTING_NAMES_MANIFEST_KEY in manifest:
        _names_path = reporting_names_path_for(args.ref)
        try:
            reporting_names = read_reporting_names(_names_path)
        except OSError as e:
            print_error(f"Reporting names table declared in the manifest but unreadable: "
                        f"{_names_path} ({e})"); sys.exit(2)
    else:
        names_warning = NO_REPORTING_NAMES_WARNING
        print(f"  ⚠ WARNING: {names_warning}", file=sys.stderr)

    try:
        queries = read_queries_generic(query_path)
    except Exception as e:
        print_error(f"Cannot read input: {query_path} ({e})"); sys.exit(2)
    if not queries:
        print_error(f"No query records parsed from: {query_path}"); sys.exit(2)

    total = len(queries)
    start = time.time()
    done = 0
    counts_conf = {"high": 0, "moderate": 0, "low": 0, "error": 0}
    # BL-7: same configurable cutoffs as _conf_tier, on the percent scale.
    tier_hi = float(thr.get("default", {}).get("tier_high", 90.0))
    tier_mod = float(thr.get("default", {}).get("tier_moderate", 75.0))

    thr = _sanitize_tau_out(thr)
    
    def _fmt(x):
        try:
            return f"{x:.6f}" if math.isfinite(x) else ""
        except Exception:
            return ""
            
    # rc9-fix: UTF-8 with BOM so Excel opens the CSV with the right encoding
    # (Vietnamese notes, "→", "≈"). The JSONL stays plain UTF-8 (no BOM).
    with open(out_csv, "w", encoding="utf-8-sig", newline="") as fcsv, \
         open(log_path, "w", encoding="utf-8") as flog:
        w = csv.writer(fcsv)
        if names_warning:
            flog.write(f"[WARNING] {names_warning}\n")
        # A1 (roadmap 1.3): header names spell out which confidence is which --
        # "*_Confidence_Heuristic_Pct" is base_conf x sep_factor (always present,
        # no probabilistic meaning); "Calibrated_Prob_Correct_Pct" is the
        # isotonic-calibrated P(correct), only computed for the primary call and
        # None/"N/A" when no curve exists for that genus. See run_query's
        # docstring in evaluate.py for the full explanation. JSON field names
        # (confidence_score / calibrated_confidence) are unchanged.
        w.writerow([
            "Sample",
            "Primary_ID", "Primary_Level", "Primary_Confidence_Heuristic_Pct",
            "Calibrated_Prob_Correct_Pct",
            "Primary_Reason",
            "Species_ID", "Species_K2P", "Species_Confidence_Heuristic_Pct",
            "Species_Status", "Species_Zone",
            "Complex_ID", "Complex_K2P", "Complex_Confidence_Heuristic_Pct",
            "Complex_Status",
            "Genus_ID", "Genus_K2P", "Genus_Confidence_Heuristic_Pct", "Genus_Status",
            "Nearest_Species", "Nearest_Accession", "Nearest_Strain",
            "Nearest_Is_Type", "RunnerUp_Species", "Margin", "Gap_Resolved",
            "Complex_Note", "Ambiguous_Candidates",
            "Recommendations", "Top_Candidates",
            # rc9-fix: appended AFTER the 30 columns above (order unchanged):
            # "; "-joined members of an ITS species group, empty otherwise.
            "Group_Members",
            # D48-N1 / D48-F F-3: appended after Group_Members (positions above unchanged).
            "Display_Name",
        ])
        
        for qid, qseq in queries:
            # M3: query QC — warn (never block) on short / N-rich / low-complexity
            # input so users can interpret a weak or "unknown" call correctly.
            _qc_ok, _qc_issues = check_sequence_quality(qseq, qid, is_query=True)
            qc_note = ("QC: " + "; ".join(_qc_issues)) if _qc_issues else ""
            if qc_note:
                flog.write(f"[QC] {qid}: {'; '.join(_qc_issues)}\n")

            out = run_query(qid, qseq, ki, ref_db, meta, thr,
                        rows, top_k=topk, reps=reps_env, band=band,
                        min_retr_score=minretr_env)

            sample = normalize_sample_id(qid)

            if jsonl_rows is not None:
                # "sample" added so error records (which may lack query_id)
                # stay attributable to their input row. D64-1: public note only.
                jsonl_rows.append(_json_sanitize(public_jsonl_record(sample, out, public_notes)))

            if out.get("status") != "success":
                w.writerow([
                    sample,
                    "ERROR", "unknown", "0.0", "N/A",
                    (out.get("message", "") + (f" | {qc_note}" if qc_note else "")),
                    "N/A", "N/A", "0.0", "error", "",
                    "N/A", "N/A", "0.0", "error",
                    "N/A", "N/A", "0.0", "error",
                    "N/A", "N/A", "N/A", "N/A", "N/A", "N/A", "N/A",
                    "", "",
                    "", "",
                    "", ""
                ])
                counts_conf["error"] += 1
                done += 1
                continue
            
            sp = out["species"]
            cx = out["complex"]
            gn = out["genus"]
            _bc = out.get("barcoding", {})

            w.writerow([
                sample,
                out.get("primary_name", "Unknown"),
                out.get("primary_level", "unknown"),
                f"{out.get('primary_confidence', 0.0):.2f}",
                (f"{out['calibrated_confidence']:.2f}"
                 if out.get("calibrated_confidence") is not None else "N/A"),
                out.get("primary_reason", ""),
                sp.get("identified", "N/A") or "N/A",
                _fmt(sp.get("k2p", float("nan"))),
                f"{sp.get('confidence_score', 0.0):.2f}",
                sp.get("status", ""),
                sp.get("zone", ""),
                cx.get("identified", "N/A") or "N/A",
                _fmt(cx.get("k2p", float("nan"))),
                f"{cx.get('confidence_score', 0.0):.2f}",
                cx.get("status", ""),
                gn.get("identified", "N/A") or "N/A",
                _fmt(gn.get("k2p", float("nan"))),
                f"{gn.get('confidence_score', 0.0):.2f}",
                gn.get("status", ""),
                str(_bc.get("nearest") or "N/A"),
                str(_bc.get("nearest_ref") or "N/A"),
                str(_bc.get("nearest_strain") or "N/A"),
                ("yes" if _bc.get("nearest_is_type") else "no"),
                str(_bc.get("runner_up") or "N/A"),
                _fmt(_bc.get("margin", float("nan"))),
                ("yes" if _bc.get("gap_resolved") else "no"),
                # rc9-fix (T3b): public note layer, not the internal curator note.
                public_note_for(out, public_notes),
                "; ".join(
                    f"{c['species']}({c['k2p']:.4f})"
                    for c in (out.get("ambiguous_candidates") or [])
                ),
                " | ".join(out.get("recommendations", []) + ([qc_note] if qc_note else [])),
                # B1.2 (roadmap 2.2): only present when run_query set it
                # (primary_level in {genus, unknown}) -- empty string for a
                # species/complex call, same convention as the other
                # optional columns above.
                ";".join(
                    f"{c['species']}:{c['d_min']:.4f}"
                    for c in (out.get("candidates") or [])
                ),
                "; ".join((out.get("species_group") or {}).get("members") or []),
                display_name_for(out.get("primary_level", "unknown"),
                                 out.get("primary_name"), reporting_names),
            ])

            primary_conf_val = out.get("primary_confidence", 0.0)
            if primary_conf_val >= tier_hi: primary_tier = "high"
            elif primary_conf_val >= tier_mod: primary_tier = "moderate"
            else: primary_tier = "low"
            counts_conf[primary_tier] = counts_conf.get(primary_tier, 0) + 1
            
            done += 1
            elapsed = time.time() - start
            rate = done/elapsed if elapsed > 0 else 0.0
            eta = (total-done)/rate if rate > 0 else 0.0
            line = (f"[PROGRESS] {done}/{total} ({done/total*100:.1f}%) | "
                    f"elapsed {elapsed:.1f}s | {rate:.2f} seq/s | ETA {eta:.1f}s")
            
            if done % 10 == 0 or done == total:
                print("\r" + line, end="", file=sys.stderr, flush=True)
                # Log at the same cadence: one [PROGRESS] line per 10 queries
                # (plus the final one) instead of one per query.
                flog.write(line + "\n")
            else:
                print("\r" + line, end="", file=sys.stderr, flush=True)

    print(file=sys.stderr)
    total_time = time.time() - start
    throughput = total/total_time if total_time > 0 else 0.0
    stats = {
        "input": query_path, "output_csv": out_csv, "log": log_path,
        "total_sequences": total, "total_time_sec": round(total_time, 3),
        "throughput_seq_per_sec": round(throughput, 3),
        "confidence_counts": counts_conf
    }
    atomic_write_json(stats_path, stats, ensure_ascii=False, indent=2)

    if jsonl_rows is not None:
        write_jsonl(out_jsonl, jsonl_rows)
        print(f"[INFO] JSONL: {out_jsonl}")

    print(f"\n[OK] Saved result: {out_csv}")
    print(f"[INFO] Log: {log_path}")
    print(f"[INFO] Stats: {stats_path}")

# ─── Simple mode (backward compatible with v1) ───

_ALLOWED_EXT = [".fasta",".fas",".fa",".txt"]

def _resolve_input_path(input_name: str) -> Tuple[str,str]:
    if os.path.exists(input_name):
        full = os.path.abspath(input_name)
        base = os.path.splitext(os.path.basename(full))[0]
        return full, base
    root = os.path.join("input", input_name)
    if os.path.exists(root):
        full = os.path.abspath(root)
        base = os.path.splitext(os.path.basename(full))[0]
        return full, base
    for ext in _ALLOWED_EXT:
        p = root + ext
        if os.path.exists(p):
            full = os.path.abspath(p)
            base = os.path.splitext(os.path.basename(full))[0]
            return full, base
    raise FileNotFoundError(f"Cannot find file for '{input_name}' in current directory or input/ with extensions {_ALLOWED_EXT}")

def cmd_simple_mode(args):
    """Backward compatible simple mode: python barcodeid_engine.py query.fasta"""
    # Simulate identify with v1 default paths
    class IdentifyArgs:
        pass
    ia = IdentifyArgs()
    ia.query = _resolve_input_path(args.input_name)[0]
    # B0.1 changed cmd_identify's ref=None default from the old v1 flat
    # layout to the data/ref.fasta manifest chain; simple mode inherits that
    # by leaving ref unset, same as running `identify` with no --ref.
    ia.ref = None
    ia.top_k = DEFAULT_IDENTIFY_TOP_K
    ia.band = DEFAULT_IDENTIFY_BAND
    ia.output_dir = "result"
    cmd_identify(ia)

# ═══════════════════════════════════════════════════════════════════════
# [K] CLI (argparse)
# ═══════════════════════════════════════════════════════════════════════

#: Shown by `--help` (top level and `identify`). The order IS the decision order.
DECISION_CASCADE_HELP = """\
decision cascade (ITS_DECISION_RULE unset or "hybrid" -- the default since rc9).
Steps are tried in this order; the first that fires is the primary call:
  species        exactly one species inside the species radius (tau_species_high of
                 the pivot genus) and it is callable (state resolvable / undetermined)
  complex        >= 2 species inside the radius, all in one CURATED complex
                 (reporting_map) with d_min <= tau_complex; or the single species
                 inside is unresolvable_in_complex. The curated complex always wins
                 over a group name; the engine never invents a complex.
  species_group  >= 2 species inside the radius that no curated complex covers (or
                 one unresolvable_uncurated species + its recorded partner). Name
                 "Genus a/b[/c]" (alphabetical, <= 3 epithets) or "Genus (ITS group,
                 n=k)"; label ITS-unresolved; members + min_k2p_members in the
                 `species_group` block of the JSON output.
  genus          nothing inside the species radius: rc6 genus tier (rules 5-6) with
                 the isotonic abstain gate, unchanged from rc6
  unknown        nothing reliable at any level (abstain beats an over-call)
Complex_Note (CSV) / complex_note (--jsonl): the public note (public_notes.csv) of
the called species; for species_group the members' public notes merged with " | ".
Empty when the species has no public note.
ITS_DECISION_RULE=rc6 keeps the pre-rc9 cascade (species -> complex -> genus ->
unknown) and reads <ref>_thresholds_quantile.json; any other value is an error.
"""


def main():
    # The console output uses box-drawing characters (──, ═) that the legacy
    # Windows cp1252 console codec cannot encode, which crashes when stdout is
    # redirected to a file. Force UTF-8 so the CLI runs on Windows too.
    for _stream in (sys.stdout, sys.stderr):
        try:
            _stream.reconfigure(encoding="utf-8")
        except Exception:
            pass

    subcommands = {"generate-mapping", "build-database", "find-best-k",
                   "build-index", "calibrate", "identify"}
    
    # Simple mode detection
    if len(sys.argv) >= 2 and sys.argv[1] not in subcommands and not sys.argv[1].startswith('-'):
        p = argparse.ArgumentParser(
            prog="barcodeid_engine (simple)",
            description="Simple mode: python barcodeid_engine.py <query_file>")
        p.add_argument("input_name", help="Query file path")
        args = p.parse_args()
        return cmd_simple_mode(args)

    ap = argparse.ArgumentParser(
        prog="barcodeid_engine",
        description=f"BarcodeID {RELEASE} — Fungal ITS Barcode Identification Pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=DECISION_CASCADE_HELP)
    # D68-1: the version label comes from barcodeid (VERSION, RELEASE), never a literal.
    ap.add_argument("--version", action="version", version=f"BarcodeID {RELEASE}")
    sp = ap.add_subparsers(dest="cmd", required=True)

    # 1. generate-mapping
    p = sp.add_parser("generate-mapping", help="Create reporting_map CSV template from ref.fasta")
    p.add_argument("ref_fasta", help="Reference FASTA file")
    p.add_argument("--output", "-o", default=None, help="Output CSV path")
    p.set_defaults(func=cmd_generate_mapping)

    # 2. build-database
    p = sp.add_parser("build-database", help="Validate mapping + QC sequences")
    p.add_argument("ref_fasta", help="Reference FASTA file")
    p.add_argument("--mapping", default=None, help="Reporting map CSV")
    p.set_defaults(func=cmd_build_database)

    # 3. find-best-k
    p = sp.add_parser("find-best-k", help="Optimize k-mer size")
    p.add_argument("ref_fasta", help="Reference FASTA file")
    p.add_argument("--mapping", default=None, help="Reporting map CSV")
    p.add_argument("--k-min", type=int, default=7, help="Min k to test")
    p.add_argument("--k-max", type=int, default=11, help="Max k to test")
    p.set_defaults(func=cmd_find_best_k)

    # 4. build-index
    p = sp.add_parser("build-index", help="Build k-mer index")
    p.add_argument("ref_fasta", help="Reference FASTA file")
    p.add_argument("-k", type=int, default=None, help="K-mer size (auto-detect if omitted)")
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--stop", type=float, default=DEFAULT_STOPWORD_DF_FRAC,
                   help="Drop k-mers occurring in more than this fraction of "
                        "references (1.0 = keep all; see DEFAULT_STOPWORD_DF_FRAC)")
    p.add_argument("--out", default=None, help="Output index path")
    p.add_argument("--keep-unmapped", action="store_true",
                   help="Index records even if absent from the reporting_map")
    p.add_argument("--mapping", default=None,
                   help="Reporting map CSV (default: <ref>_reporting_map.csv)")
    p.set_defaults(func=cmd_build_index)

    # 5. calibrate
    p = sp.add_parser("calibrate", help="Auto-calibrate thresholds")
    p.add_argument("ref_fasta", help="Reference FASTA file")
    p.add_argument("--mapping", default=None, help="Reporting map CSV")
    p.add_argument("--out", default=None, help="Output thresholds JSON")
    p.add_argument("--band", type=int, default=64)
    p.add_argument("--max-within", type=int, default=50)
    p.add_argument("--max-between", type=int, default=200)
    p.add_argument("--max-complex", type=int, default=300)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--method", choices=["quantile", "nn"], default=DEFAULT_CALIBRATE_METHOD,
                   help="nn = calibrate v3 nearest-neighbour thresholds (default since "
                        "rc9; the file the hybrid decision rule reads); "
                        "quantile = rc6 behaviour, bit-for-bit (the file "
                        "ITS_DECISION_RULE=rc6 reads: <ref>_thresholds_quantile.json)")
    p.set_defaults(func=cmd_calibrate)

    # 6. identify
    p = sp.add_parser("identify", help="Identify query sequences",
                      formatter_class=argparse.RawDescriptionHelpFormatter,
                      epilog=DECISION_CASCADE_HELP)
    p.add_argument("query", help="Query FASTA file")
    p.add_argument("--ref", default=None,
                   help="Reference FASTA (auto-resolves index/thresholds/mapping); "
                        "defaults to data/ref.fasta when omitted")
    p.add_argument("--legacy-v1-paths", action="store_true",
                   help="Use the pre-manifest v1 default paths "
                        "(index/kmer_index.pkl.gz, models/thresholds.json, "
                        "data/reporting_map.csv) instead of the data/ref.fasta "
                        "manifest chain. Not manifest-verified; --ref (default "
                        "data/ref.fasta) only serves the legacy guard: a missing "
                        "legacy file, an unreadable manifest, or a legacy map whose "
                        "sha differs from that manifest's reporting_map stops the "
                        "run. Only for a deployment still on that layout (not "
                        "shipped any more).")
    p.add_argument("--top-k", type=int, default=DEFAULT_IDENTIFY_TOP_K)
    p.add_argument("--band", type=int, default=DEFAULT_IDENTIFY_BAND)
    p.add_argument("--output-dir", default="result")
    p.add_argument("--jsonl", action="store_true",
                   help="Also write {base}_result.jsonl with the per-query "
                        "run_query dict (one JSON object per line); the note "
                        "field is the public complex_note, as in the CSV")
    p.add_argument("--no-verify", action="store_true",
                   help="Skip manifest hash verification (BL-1). Runs against "
                        "possibly-stale artifacts intentionally; use with care.")
    p.add_argument("--thresholds", default=DEFAULT_THRESHOLDS_PATH,
                   help="Thresholds JSON to use instead of the one resolved next "
                        "to --ref (<ref>_thresholds.json by default, "
                        "<ref>_thresholds_quantile.json under ITS_DECISION_RULE=rc6). "
                        "Not needed for the shipped database. Only this file is "
                        "swapped; it is not manifest-verified.")
    p.set_defaults(func=cmd_identify)

    args = ap.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()
