"""Reporting map, type-strain detection, and per-record metadata.

Pure move from barcodeid_engine.py (BL-5a): no logic changes.
"""

import csv
import os
import sys
import warnings
from typing import Dict, List, Optional, Tuple

from barcodeid.io_fasta import extract_accession, genus_from_key, read_fasta

# ═══════════════════════════════════════════════════════════════════════
# [E] METADATA — from v1, kept 100% + generate_reporting_map_template
# ═══════════════════════════════════════════════════════════════════════

def read_reporting_map(path: str) -> List[dict]:
    rows=[]
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        r=csv.DictReader(f)
        req = {"accession","binomial","genus","complex"}
        miss = list(req - set(r.fieldnames or []))
        if miss:
            print("[ERROR] Missing columns:", miss, file=sys.stderr); sys.exit(2)
        for row in r:
            d={k:(row.get(k,"") or "").strip() for k in r.fieldnames}
            rows.append(d)
    return rows

def _is_type_strain(strain: str) -> bool:
    """True if `strain` marks type material: the " (T)" suffix used by the
    reference FASTA (e.g. "CBS_682.71 (T)"). The suffix match requires "(T)"
    to be the exact end of the (stripped) string, not merely present
    anywhere, so an incidental "(T)" substring mid-strain doesn't
    false-positive.

    D48-E13: the legacy literal "TYPE" substring rule is gone. It matched
    "non-type strain" as type material, and the curated FASTA carries no
    legacy marker any more (run6: 0 headers; D46-E1 gate).

    2026-08-21 fix: converter_a1.py appends " [ITSx_trimmed]" AFTER the
    " (T)" marker for trimmed type records (converter A1 specification,
    section 3b), which silently broke the exact-suffix check below for
    every trimmed type record (439 in the v3 DB). Only that exact literal
    marker is stripped before the end check -- unrelated trailing text
    still must not match, preserving the original false-positive guard."""
    s = (strain or "").strip()
    if s.endswith(" [ITSx_trimmed]"):
        s = s[: -len(" [ITSx_trimmed]")]
    return s.endswith(" (T)")


def build_metadata(ref_db: Dict[str,str], reporting_rows: List[dict]) -> Dict[str,dict]:
    acc2row = {(row["accession"] or "").strip(): row for row in reporting_rows}
    sp2cx = {}
    cx2species: Dict[str, set] = {}
    # Every non-empty complex_status value seen for a complex (may hold a
    # typo or a mix of values, e.g. hand-edited outside build-database's
    # validation) -- only used below to check for the single exact,
    # case-sensitive marker "pending"; anything else is simply not granted
    # pending status here (build-database's own validation is the hard gate
    # for a genuinely bad value, since this function never sys.exits).
    cx_status_values: Dict[str, set] = {}
    # Optional per-row clinical note explaining a species' complex status
    # (e.g. why it is NOT split, or a caveat on an existing complex call).
    # The column is optional: a reporting_map without it (every shipped map
    # today) simply yields no notes, via row.get(..., "") below -- this is
    # additive, not a new required column.
    sp2note = {}
    for row in reporting_rows:
        cx = (row.get("complex", "") or "").strip()
        if cx and not cx.lower().endswith("_cpx"):
            # D23-E15: never drop a complex silently (build-database hard-errors on it).
            warnings.warn(f"Complex {cx!r} of {row.get('binomial', '')!r} does not end with '_cpx'; "
                          f"ignored -- the species reports without a complex")
        if cx and cx.lower().endswith("_cpx"):
            sp = (row.get("binomial", "") or "").strip().replace(" ", "_")
            if sp:
                cx2species.setdefault(cx, set()).add(sp)
                status = (row.get("complex_status", "") or "").strip()
                if status:
                    cx_status_values.setdefault(cx, set()).add(status)
                if sp in sp2cx and sp2cx[sp] != cx:
                    warnings.warn(
                        f"Species {sp} assigned to multiple complexes: "
                        f"{sp2cx[sp]} and {cx}"
                    )
                sp2cx[sp] = cx
        note = (row.get("complex_reporting_note", "") or "").strip()
        if note:
            sp = (row.get("binomial", "") or "").strip().replace(" ", "_")
            if sp:
                sp2note[sp] = note

    # B1.1 (roadmap 2.3): a complex explicitly flagged complex_status=
    # "pending" (exact, case-sensitive) never reports at complex level,
    # regardless of species count. A singleton is the expected case --
    # reporting a "complex" of one species is meaningless. A complex that
    # has since grown to >= 2 species but still carries the flag is
    # deliberately NOT auto-activated: lifting the flag is a curator's
    # explicit decision (matching this project's curation-is-explicit
    # design, see design invariant #6), not something species count
    # alone should trigger. Either way the species reports as if it had no
    # complex at all (complex_member_of=None below), same as pre-B1.1.
    pending_complexes = {cx for cx, vals in cx_status_values.items()
                         if vals == {"pending"}}
    if pending_complexes:
        singleton_pending = sorted(cx for cx in pending_complexes
                                   if len(cx2species[cx]) < 2)
        eligible_pending = sorted(cx for cx in pending_complexes
                                  if len(cx2species[cx]) >= 2)
        if singleton_pending:
            warnings.warn(
                f"{len(singleton_pending)} complex(es) pending expansion "
                f"(single species, complex_status=pending): "
                f"{singleton_pending}. Reporting at species/genus level "
                f"only until a second species is added."
            )
        if eligible_pending:
            warnings.warn(
                f"{len(eligible_pending)} complex(es) have >= 2 species and "
                f"are eligible to activate, but complex_status=pending is "
                f"still set: {eligible_pending}. Remove the flag to enable "
                f"complex-tier reporting for them."
            )

    meta = {}
    for rid in ref_db.keys():
        row = acc2row.get(extract_accession(rid))
        if not row:
            warnings.warn(
                f"Record {rid} (accession {extract_accession(rid)!r}) has no "
                f"matching row in the reporting_map; it will be loaded from the "
                f"FASTA but excluded from identification and reporting. Add it "
                f"to the reporting_map or drop it from the reference FASTA."
            )
            continue
        species_name = (row.get("binomial", "") or "").strip().replace(" ", "_")
        genus_name = (row.get("genus", "") or "").strip()
        if not species_name:
            warnings.warn(f"Record {rid} has no binomial name, skipping")
            continue
        complex_name = sp2cx.get(species_name)
        if complex_name in pending_complexes:
            complex_name = None
        meta[rid] = {
                    "species": species_name,
                    "genus": genus_name,
                    "report_level": "species",
                    "report_key": species_name,
                    "genus_from_key": genus_from_key(species_name),
                    "complex_member_of": complex_name,
                    "complex_reporting_note": sp2note.get(species_name),
                    "priority": 1 if _is_type_strain(row.get("strain", "")) else 0,
                    # Carried through so a call can name the voucher it matched.
                    "strain": (row.get("strain", "") or "").strip(),
                }
    return meta

def parse_species_from_header(header: str) -> Tuple[Optional[str], Optional[str], Optional[str]]:
    """Return (genus, species, complex_if_encoded) from header."""
    h = header.lstrip('>')
    parts = [p.strip() for p in h.split('|')]
    if len(parts) < 2:
        return None, None, None
    gs = parts[1]
    if '_' not in gs:
        return None, None, None
    genus, species = gs.split('_', 1)
    return genus, species, None

def extract_strain(header: str) -> str:
    h = header.lstrip('>')
    parts = [p.strip() for p in h.split('|')]
    return parts[-1] if len(parts) >= 3 else ''

def generate_reporting_map_template(ref_fasta_path: str, output_csv: str):
    """
    Parse FASTA headers (format: >accession|Genus_species|strain)
    → create reporting_map CSV template with columns:
      accession, binomial, genus, complex, strain, current_nomenclature, notes
    """
    recs = read_fasta(ref_fasta_path)
    rows = []
    for header, seq in recs:
        acc = extract_accession(header)
        parts = header.lstrip('>').split('|')
        binomial = parts[1].strip() if len(parts) >= 2 else ""
        genus = binomial.split('_')[0] if '_' in binomial else ""
        strain = parts[2].strip() if len(parts) >= 3 else ""
        is_type = _is_type_strain(strain)
        rows.append({
            "accession": acc,
            "binomial": binomial,
            "genus": genus,
            "complex": "",
            "strain": strain,
            "is_type_strain": "yes" if is_type else "",
            "current_nomenclature": "",
            "notes": "",
            "seq_length": len(seq),
        })
    
    fieldnames = ["accession","binomial","genus","complex","strain",
                  "is_type_strain","current_nomenclature","notes","seq_length"]
    with open(output_csv, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    
    species = set(r["binomial"] for r in rows if r["binomial"])
    genera = set(r["genus"] for r in rows if r["genus"])
    return len(rows), len(species), len(genera)
