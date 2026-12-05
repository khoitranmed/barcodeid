"""Case definitions shared by the golden test and its regenerator.

Kept in one place so the test and `make_golden.py` can never drift apart and
compare different inputs.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import barcodeid_engine as E  # noqa: E402
from barcodeid.kmer_index import load_index  # noqa: E402

# Each case names a reference accession to use as the query.
#
# Coverage matters more than case count here. An exact self-hit only ever
# exercises Rule 1 (HIGH_CONFIDENCE_SPECIES) at K2P=0, so a golden file built
# only from self-hits would stay green while every harder path rotted. The
# `mutate` cases walk a query away from its reference to reach the lower-
# confidence and complex/genus rules; `synthetic_ood` leaves the reference set
# entirely.
#
# `rc` flips the query to the reverse strand. Sanger reads arrive in either
# orientation, and that is the only reason the aligner tries both strands at
# all, so it must be covered.
#
# Accessions were repointed for Phase 0.1 (2026-08-25): the 288-record demo
# DB these cases were built against is superseded by the 3090-record release
# DB, whose headers use dotted NCBI accessions ("NR_111348.1", not
# "NR111348") — a plain substring match on the old bare accessions no longer
# matches anything. Two anchor species (Candida_metapsilosis,
# Candida_orthopsilosis) are also not in the new DB at all (a real,
# documented gap — decision D15), so
# those cases were repointed to different real type strains that keep the
# same *role* (self-hit / reverse-strand / mutation-robustness / distinct
# complex coverage), not just a renamed accession for the same species.
# `tests/golden_calls.json` was regenerated from these cases and the diff
# reviewed (phase-0 build/calibrate report).
CASES: List[Dict[str, Any]] = [
    # ── exact self-hits: Rule 1, the happy path ──
    {"name": "aspergillus_type_balanced", "acc": "NR_111348.1", "rc": False, "top_k": 50},
    {"name": "candida_parapsilosis_type", "acc": "FJ872016.1", "rc": False, "top_k": 50},
    {"name": "saccharomyces_kudriavzevii_type", "acc": "NR_111355.1", "rc": False, "top_k": 50},
    {"name": "trichosporon_type_fast", "acc": "NR_073254.1", "rc": False, "top_k": 20},
    {"name": "aspergillus_type_thorough", "acc": "NR_111348.1", "rc": False, "top_k": 100},
    # ── reverse strand: same query, same call ──
    {"name": "candida_parapsilosis_reverse_strand", "acc": "FJ872016.1", "rc": True, "top_k": 50},
    # ── divergent queries: push off the reference toward the coarser rules ──
    {"name": "candida_parapsilosis_mut_2pct", "acc": "FJ872016.1", "rc": False,
     "top_k": 50, "mutate": 0.02},
    {"name": "candida_parapsilosis_mut_8pct", "acc": "FJ872016.1", "rc": False,
     "top_k": 50, "mutate": 0.08},
    {"name": "candida_parapsilosis_mut_8pct_reverse", "acc": "FJ872016.1", "rc": True,
     "top_k": 50, "mutate": 0.08},
    {"name": "aspergillus_mut_15pct", "acc": "NR_111348.1", "rc": False,
     "top_k": 50, "mutate": 0.15},
    # ── genus-level: CRYPTIC ambiguity demotes an exact self-hit off species ──
    # Aspergillus_costiformis has 4 tied K2P=0 candidates in one genus (no
    # complex assigned) in the 3090-record release DB, so an exact self-hit
    # still lands at genus, not species — a distinct decision path from the
    # mutation-driven decay cases above (no golden case reached "genus" after
    # the DB swap without this; see test_golden_covers_more_than_the_happy_path).
    {"name": "aspergillus_costiformis_cryptic_genus", "acc": "NR_135434.1", "rc": False,
     "top_k": 50},
    # ── D20 complex curation pin (an earlier database build, complex curation round 2) ──
    # Before D20 the golden file had no Trichophyton case, so the suite stayed
    # green whether the D20 reassignment (5 species -> Trichophyton_benhamiae_cpx)
    # was applied correctly or not. These four self-hits pin the *complex* the
    # engine reports for each: two moved species (benhamiae, concentricum), one
    # that stays in mentagrophytes_cpx, and Talaromyces_marneffei, which D20
    # explicitly kept OUT of pinophilus_cpx. Type material where the DB has it.
    {"name": "trichophyton_benhamiae_type_d20", "acc": "NR_103705.1", "rc": False, "top_k": 50},
    {"name": "trichophyton_concentricum_type_d20", "acc": "NR_144903.1", "rc": False, "top_k": 50},
    {"name": "trichophyton_mentagrophytes_type_d20", "acc": "OM283542.1", "rc": False, "top_k": 50},
    {"name": "talaromyces_marneffei_type_d20", "acc": "NR_103671.2", "rc": False, "top_k": 50},
    # ── out of distribution: nothing in the reference set is close ──
    {"name": "synthetic_ood", "synthetic": True, "rc": False, "top_k": 50},
    # ── rc9 hybrid rule (T1, v1.0-rc9): decision paths the rc6 cascade never had ──
    # `rc9_only` cases are NOT part of golden_calls_rc6.json: that file is the
    # pre-rc9 golden kept byte-identical (test_golden_rc6.py), so it can only
    # ever describe the 16 cases that existed when the rc6 cascade was current.
    # A. amstelodami type-less self-hit: four species inside the species radius
    # (amstelodami / chevalieri / costiformis / montevidensis) that no curated
    # complex covers => species_group named by count (> SPECIES_GROUP_MAX_NAMED).
    {"name": "aspergillus_amstelodami_species_group", "acc": "MH858696.1", "rc": False,
     "top_k": 50, "rc9_only": True},
    # T. marneffei non-type self-hit: species call whose complex_reporting_note
    # ("ITS does not separate T. marneffei from ... pinophilus complex") must reach
    # the output -- the note is the clinical warning, so the golden pins it.
    {"name": "talaromyces_marneffei_note", "acc": "OW988253.1", "rc": False,
     "top_k": 50, "rc9_only": True},
    # A. arborescens type: five Alternaria species inside the radius (alternata /
    # arborescens / chartarum / daucifolii / destruens), the largest group in the
    # shipped DB => "Alternaria (ITS group, n=5)".
    {"name": "alternaria_arborescens_type_group5", "acc": "NR_135927.1", "rc": False,
     "top_k": 50, "rc9_only": True},
    # T. benhamiae type walked 3 % off its reference: outside Trichophyton's nn
    # species radius (tau_species_high 0.0023) but inside its genus radius
    # (0.0796) => steps 4-5, the rc6 genus tier + isotonic gate. Under the hybrid
    # rule no other case reaches "genus" (costiformis became a species_group), and
    # test_candidates_list needs a genus call, so this one pins that path.
    {"name": "trichophyton_benhamiae_mut_3pct_genus", "acc": "NR_103705.1", "rc": False,
     "top_k": 50, "mutate": 0.03, "rc9_only": True},
]

#: The cases golden_calls_rc6.json covers: exactly the pre-rc9 set, in order.
RC6_CASES: List[Dict[str, Any]] = [c for c in CASES if not c.get("rc9_only")]

#: Fields pinned per case. The rc6 golden keeps the original eight so the file
#: stays byte-identical to the pre-rc9 golden_calls.json; the default (hybrid)
#: golden adds the two fields the hybrid rule introduced.
GOLDEN_FIELDS_RC6: Tuple[str, ...] = (
    "primary_level", "primary_name", "primary_reason", "primary_confidence",
    "pivot_genus", "nearest", "nearest_ref", "nearest_k2p",
)
GOLDEN_FIELDS_HYBRID: Tuple[str, ...] = GOLDEN_FIELDS_RC6 + (
    "complex_reporting_note", "species_group_members",
)


def golden_record(out: Dict[str, Any], fields: Tuple[str, ...]) -> Dict[str, Any]:
    """The pinned view of one run_query() result, in `fields` order."""
    sg = out.get("species_group") or {}
    full = {
        "primary_level": out.get("primary_level"),
        "primary_name": out.get("primary_name"),
        "primary_reason": out.get("primary_reason"),
        "primary_confidence": round(float(out.get("primary_confidence") or 0.0), 6),
        "pivot_genus": out.get("pivot_genus"),
        "nearest": out["barcoding"]["nearest"],
        "nearest_ref": out["barcoding"]["nearest_ref"],
        "nearest_k2p": round(float(out["barcoding"]["nearest_k2p"]), 6),
        "complex_reporting_note": out.get("complex_reporting_note"),
        "species_group_members": sg.get("members"),
    }
    return {f: full[f] for f in fields}

# Fixed seed: golden cases must be byte-identical run to run, on every machine.
_MUTATION_SEED = 20260715


def _mutate(seq: str, frac: float, seed: int) -> str:
    """Substitute `frac` of positions with a different base, deterministically.

    Substitutions only (no indels): this walks the query away from its reference
    in K2P space, which is what the decision rules key off.
    """
    import random
    rng = random.Random(seed)
    bases = "ACGT"
    out = list(seq)
    positions = [i for i, ch in enumerate(out) if ch in bases]
    n = int(len(positions) * frac)
    for i in rng.sample(positions, n):
        out[i] = rng.choice([b for b in bases if b != out[i]])
    return "".join(out)


def _synthetic_ood(seed: int = _MUTATION_SEED) -> str:
    """A random ACGT sequence of typical ITS length — related to nothing."""
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(520))


def build_case_queries(ref_db: Dict[str, str], case: Dict[str, Any]) -> Tuple[str, str]:
    """Resolve a case to (query_id, query_sequence). Deterministic by construction."""
    if case.get("synthetic"):
        seq = _synthetic_ood()
        header = "synthetic"
    else:
        hits = [(h, s) for h, s in ref_db.items() if case["acc"] in h]
        if len(hits) != 1:
            raise AssertionError(
                f"case {case['name']}: expected 1 reference matching {case['acc']!r}, "
                f"found {len(hits)}")
        header, seq = hits[0]
        if case.get("mutate"):
            seq = _mutate(seq, case["mutate"], _MUTATION_SEED)
    if case["rc"]:
        seq = E.rc(seq)
    return f"{case['name']}::{header}", seq


def load_db():
    """Load the shipped database exactly as app.load_resources / `identify`
    with no `--ref` now do (B0.1): the data/ref.fasta manifest chain. The
    thresholds file follows ITS_DECISION_RULE (T1): `ref_thresholds.json` (nn)
    by default, `ref_thresholds_quantile.json` under rc6 -- read the variable
    BEFORE calling this, not after; the file is loaded here.

    `load_index` dispatches by magic bytes, not by filename -- the shipped
    artifact has been the v2 flat `.barcodeid.npz` format (BL-5b) since Phase
    0.1's rebuild, so a hardcoded `gzip.open` + custom unpickler here would
    silently break every golden/retrieval test the moment the legacy pickle
    was replaced. Delegate to the real loader and resolver instead of
    re-implementing (and re-diverging from) them.

    Was `index/kmer_index.pkl.gz` + `data/reporting_map.csv` +
    `models/thresholds.json` until B0.1: that index was a stale pre-D17/D18
    snapshot (3090 records, 8 since-renamed + 1 since-removed vs. today's
    3089-record canonical data/ref_k11_index.barcodeid.npz), kept alive only by
    this fixture and by app.py's/cli.py's now-fixed hardcoded defaults. The
    other two files were already byte-identical to their data/ref_* canonical
    counterparts (confirmed by hash before this change), so only the index
    actually changes here.
    """
    files = E.resolve_ref_files(str(REPO_ROOT / "data" / "ref.fasta"))
    ki, ref_db = load_index(files["index"])
    rows = E.read_reporting_map(files["reporting_map"])
    meta = E.build_metadata(ref_db, rows)
    with open(files["thresholds"], "r", encoding="utf-8") as fh:
        thr = E._sanitize_tau_out(json.load(fh))
    return ki, ref_db, meta, thr, rows
