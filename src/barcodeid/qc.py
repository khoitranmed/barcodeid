"""Sequence and reference QC helpers.

Pure move from barcodeid_engine.py (BL-5a): no logic changes.
"""

import csv
import math
import os
from collections import Counter
from typing import Any, Dict, List, Optional, Set, Tuple

from barcodeid.config import (
    MIN_SEQUENCE_LENGTH, MAX_SEQUENCE_LENGTH, MAX_N_PERCENT,
    MIN_GC_PERCENT, MAX_GC_PERCENT, LOW_COMPLEXITY_THRESHOLD,
    QUERY_MIN_SEQUENCE_LENGTH, QUERY_MAX_SEQUENCE_LENGTH, QUERY_MAX_N_PERCENT,
)
from barcodeid.io_fasta import read_fasta, extract_accession
from barcodeid.kmer_index import only_acgt
from barcodeid.metadata import extract_strain, parse_species_from_header

def safe_div(a: float, b: float, default: float = 0.0) -> float:
    return a / b if b != 0 else default

def gc_content(seq: str) -> float:
    s = only_acgt(seq)
    if not s: return 0.0
    return (s.count('G') + s.count('C')) / len(s)

def single_base_max_fraction(seq: str) -> float:
    s = only_acgt(seq)
    if not s: return 0.0
    c = Counter(s)
    return c.most_common(1)[0][1] / len(s)

def load_length_cap_exceptions(path: str) -> Dict[str, int]:
    """accession -> registered_length, from a length-cap exceptions
    CSV (columns: accession, registered_length, reason, evidence_ref,
    decision_ref). This is an ALLOWLIST, never a blanket relaxation: only
    accessions literally listed here may exceed MAX_SEQUENCE_LENGTH, and only
    at exactly the length reviewed at registration time (see
    check_sequence_quality)."""
    out: Dict[str, int] = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            out[row["accession"]] = int(row["registered_length"])
    return out


#: D23-E15: reference-QC issue codes that are fatal (priority 1). check_ref_quality
#: buckets by code; it used to match the words 'short'/'long'/'invalid' in the message,
#: so "Length cap exception mismatch" fell into priority 2 and the build passed.
PRIORITY1_CODES = frozenset({"TOO_SHORT", "TOO_LONG", "LENGTH_CAP_MISMATCH", "INVALID_CHARS"})


def sequence_issues(
    seq: str, seq_id: str, is_query: bool = False,
    length_cap_exceptions: Optional[Dict[str, int]] = None,
) -> List[Tuple[str, str]]:
    """[(code, message)] for one sequence; messages as check_sequence_quality reports them."""
    issues: List[Tuple[str, str]] = []
    slen = len(seq)
    min_len = QUERY_MIN_SEQUENCE_LENGTH if is_query else MIN_SEQUENCE_LENGTH
    max_len = QUERY_MAX_SEQUENCE_LENGTH if is_query else MAX_SEQUENCE_LENGTH
    max_n_pct = QUERY_MAX_N_PERCENT if is_query else MAX_N_PERCENT

    if slen < min_len: issues.append(("TOO_SHORT", f"Too short: {slen} bp (min {min_len})"))
    if slen > max_len:
        registered = (length_cap_exceptions or {}).get(seq_id)
        if registered is None:
            issues.append(("TOO_LONG", f"Too long: {slen} bp (max {max_len})"))
        elif registered != slen:
            # Fail loud on drift: a registered exception is reviewed at a
            # specific length. Silently passing a changed sequence would let
            # an edited/re-fetched record sail through under someone else's
            # review; silently re-registering would erase the audit trail.
            issues.append((
                "LENGTH_CAP_MISMATCH",
                f"Length cap exception mismatch for {seq_id}: registered "
                f"{registered} bp, actual {slen} bp -- re-review required"
            ))
        # else: registered == slen, exception applies, no "Too long" issue.

    su = seq.upper()
    invalid = set(su) - set('ACGTRYWSMKHBVDN-')
    if invalid: issues.append(("INVALID_CHARS", f"Invalid characters: {invalid}"))

    n_frac = safe_div(su.count('N'), slen)
    if n_frac > max_n_pct: issues.append(("N_FRACTION", f"N fraction {n_frac:.1%} exceeds {max_n_pct:.0%}"))

    gc = gc_content(seq)
    if gc < MIN_GC_PERCENT or gc > MAX_GC_PERCENT:
        issues.append(("GC_RANGE", f"GC content {gc:.1%} outside [{MIN_GC_PERCENT:.0%}, {MAX_GC_PERCENT:.0%}]"))

    sbf = single_base_max_fraction(seq)
    if sbf > LOW_COMPLEXITY_THRESHOLD:
        issues.append(("LOW_COMPLEXITY",
                       f"Low complexity: single base {sbf:.1%} > {LOW_COMPLEXITY_THRESHOLD:.0%}"))
    return issues


def check_sequence_quality(
    seq: str, seq_id: str, is_query: bool = False,
    length_cap_exceptions: Optional[Dict[str, int]] = None,
) -> Tuple[bool, List[str]]:
    issues = [m for _, m in sequence_issues(seq, seq_id, is_query, length_cap_exceptions)]
    return (len(issues) == 0), issues

def check_ref_quality(ref_file: str, length_cap_exceptions: Optional[Dict[str, int]] = None) -> Tuple[bool, Dict]:
    results: Dict[str, Any] = {
        'total_sequences': 0,
        'priority1_issues': [],
        'priority2_issues': [],
        'sequence_stats': {'min_length': float('inf'), 'max_length': 0,
                           'mean_length': 0.0, 'lengths': []},
        'unique_genera': set(),
        'unique_species': set(),
        'duplicate_accessions': [],
    }
    sequences = read_fasta(ref_file)
    results['total_sequences'] = len(sequences)
    accessions_seen: Set[str] = set()

    for header, seq in sequences:
        acc = extract_accession(header)
        genus, species, _ = parse_species_from_header(header)
        strain = extract_strain(header)

        if acc in accessions_seen:
            results['duplicate_accessions'].append(acc)
            results['priority1_issues'].append(f"Duplicate accession: {acc}")
        accessions_seen.add(acc)

        if '|' not in header:
            results['priority1_issues'].append(f"Bad header format: {header[:60]}")
        if not genus or not species:
            results['priority1_issues'].append(f"Cannot parse genus/species: {header[:60]}")
        else:
            results['unique_genera'].add(genus)
            results['unique_species'].add((genus, species))

        if not strain:
            results['priority2_issues'].append(f"Missing strain: {acc}")

        for code, iss in sequence_issues(seq, acc, is_query=False,
                                         length_cap_exceptions=length_cap_exceptions):
            bucket = 'priority1_issues' if code in PRIORITY1_CODES else 'priority2_issues'
            results[bucket].append(f"{acc}: {iss}")

        slen = len(seq)
        results['sequence_stats']['lengths'].append(slen)
        results['sequence_stats']['min_length'] = min(results['sequence_stats']['min_length'], slen)
        results['sequence_stats']['max_length'] = max(results['sequence_stats']['max_length'], slen)

    lengths = results['sequence_stats']['lengths']
    results['sequence_stats']['mean_length'] = sum(lengths) / len(lengths) if lengths else 0.0
    return len(results['priority1_issues']) == 0, results

# ═══════════════════════════════════════════════════════════════════════
# PRINT HELPERS
# ═══════════════════════════════════════════════════════════════════════
