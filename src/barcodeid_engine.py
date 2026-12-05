#!/usr/bin/env python3
"""
barcodeid_engine.py
=============
BarcodeID — command-line entry point
Pipeline commands for building a reference database and identifying sequences.

Commands:
  generate-mapping  — create reporting_map CSV template from ref.fasta
  build-database    — validate mapping + QC sequences
  find-best-k       — optimize k-mer size
  build-index       — build k-mer inverted index
  calibrate         — auto-calibrate thresholds (quantile + reliability)
  identify          — identify query sequences

Simple mode:
  python barcodeid_engine.py query.fasta
"""

import sys, os, re, csv, gzip, json, math, pickle, random, argparse, time, warnings
import numpy as np
from collections import defaultdict, Counter
from typing import List, Tuple, Dict, Optional, Any, Set
from itertools import combinations
from datetime import datetime

from barcodeid import RELEASE, VERSION
# ═══════════════════════════════════════════════════════════════════════
# [A] CONSTANTS & HELPERS — moved to barcodeid.config (BL-5a)
# ═══════════════════════════════════════════════════════════════════════
from barcodeid.config import (
    _env_float, _env_int,
    ABSOLUTE_GENUS_MAX, _IUPAC, K2P_SATURATION_CEILING,
    MIN_SEQUENCE_LENGTH, MAX_SEQUENCE_LENGTH, MAX_N_PERCENT,
    MIN_GC_PERCENT, MAX_GC_PERCENT, LOW_COMPLEXITY_THRESHOLD,
    QUERY_MIN_SEQUENCE_LENGTH, QUERY_MAX_SEQUENCE_LENGTH, QUERY_MAX_N_PERCENT,
    ORIENTATION_PROBE_MIN_MARGIN, CALIB_MIN_CLASS_SUPPORT,
    DEFAULT_STOPWORD_DF_FRAC,
    decision_rule, DECISION_RULE_HYBRID, DECISION_RULE_RC6,   # T3: app header label
)

from barcodeid.io_fasta import (
    _open_text_auto, read_fasta, looks_like_seq, _is_fasta_text,
    read_queries_generic, _json_sanitize, write_jsonl, extract_accession,
    normalize_sample_id, genus_from_key, quantile_from_sorted,
    get_ref_basename, resolve_ref_files,
    thresholds_path_for, write_manifest_entries,   # T3: app Build DB step 5 (quantile → nn)
)
from barcodeid.kmer_index import (
    _RC, _VALID, rc, only_acgt, KmerIndex,
    _read_index_params, load_index, save_index,
)
from barcodeid.align import (
    align_semiglobal_banded, probe_orientation,
    best_oriented_alignment, k2p_from_pairwise, k2p_with_coverage,
)
from barcodeid.metadata import (
    read_reporting_map, _is_type_strain, build_metadata,
    parse_species_from_header, extract_strain, generate_reporting_map_template,
)
from barcodeid.calibrate import (
    _partition_references, _finite_k2p_pair, _pava_nondecreasing,
    _fit_isotonic_decreasing, _calib_predict, _expected_calibration_error,
    _calibration_cv_metrics, _constant_within_decision_range,
    _degenerate_reason, _curve_is_usable, _build_calibration_artifact,
)
from barcodeid.evaluate import (
    _default_thr, _conf_tier, _intra_quantile_for_genus, _tau_out_of_genus,
    _get_taus_for_key, _select_pivot_genus, _evaluate_species_level,
    _cap_tau_complex, _evaluate_complex_level, _evaluate_genus_level,
    _get_decision_thresholds, run_query, _calibrated_confidence,
    LEVEL_SPECIES_GROUP, SPECIES_GROUP_LABEL, RC6_FALLBACK_PREFIX,   # T3: app species_group card
    _LEVEL_ORDER, _get_tau_abstain, _abstain_downgrade,
)

# ── BL-5a shim tail ────────────────────────────────────────────────────
# The engine now lives in the barcodeid package; this module re-exports the
# public API (imports above) so `import barcodeid_engine` and `python
# barcodeid_engine.py ...` keep working unchanged.
from barcodeid.evaluate import _sanitize_tau_out
from barcodeid.qc import (
    safe_div, gc_content, single_base_max_fraction,
    load_length_cap_exceptions, check_sequence_quality, check_ref_quality,
)
from barcodeid.cli import (
    print_header, print_section, print_error, print_success,
    cmd_generate_mapping, cmd_build_database, _build_eval_ids, _kmer_eval_at_k,
    cmd_find_best_k, cmd_build_index, cmd_calibrate, cmd_identify,
    _ALLOWED_EXT, _resolve_input_path, cmd_simple_mode, main,
    _parse_max_between_overrides,
    public_notes_path_for, read_public_notes, public_note_for,   # T3b: public note layer
)

if __name__ == "__main__":
    main()
