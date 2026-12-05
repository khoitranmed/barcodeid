"""Threshold system, 3-level evaluation, decision logic, and run_query.

Pure move from barcodeid_engine.py (BL-5a): no logic changes.
"""

import math
import os
import warnings
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

from barcodeid.config import (
    ABSOLUTE_GENUS_MAX, COVERAGE_MIN_FRAC, _env_float, _env_int, decision_rule,
    DECISION_RULE_HYBRID as _DECISION_RULE_HYBRID,
    DECISION_RULE_RC6 as _DECISION_RULE_RC6,
)
from barcodeid.kmer_index import KmerIndex
from barcodeid.align import (
    align_semiglobal_banded, best_oriented_alignment, probe_orientation,
    k2p_with_coverage,
)
from barcodeid.io_fasta import extract_accession
from barcodeid.metadata import _is_type_strain
from barcodeid.calibrate import _calib_predict, _curve_is_usable

def _default_thr(thresholds: Dict) -> Dict:
    """The thresholds["default"] block, tolerant of missing/None thresholds."""
    return (thresholds or {}).get("default", {}) or {}

def _conf_tier(conf_score: float, thresholds: Dict) -> str:
    """Tier a 0-1 confidence score. Cutoffs are configurable via
    thresholds["default"] keys tier_high / tier_moderate (percent scale,
    defaults 90.0 / 75.0 — identical to the previous hardcoded values)."""
    d = _default_thr(thresholds)
    hi = float(d.get("tier_high", 90.0)) / 100.0
    mod = float(d.get("tier_moderate", 75.0)) / 100.0
    return "high" if conf_score >= hi else ("moderate" if conf_score >= mod else "low")

def _intra_quantile_for_genus(genus: str, dflt: Dict) -> float:
    """Which intraspecies quantile calibrate uses for tau_low of this genus.
    Genera in calib_high_intra_quantile_genera (default Fusarium/Malassezia/
    Talaromyces/Mucor — broad intraspecies ITS spread) get the looser
    intra_quantile_special. List derived quantitatively via the
    (q98-q95)>0.010 & n_pairs>=20 criterion (quantile-criteria check,
    2026-08-27); Talaromyces/Mucor added
    per D19 (2026-08-27) after the 9-genus threshold audit confirmed both as
    genuine "da hinh that, nhe" (no suspect record, not a data artifact).
    Re-run the quantile-criteria check whenever
    the reference DB changes to check this list still holds."""
    special = dflt.get("calib_high_intra_quantile_genera",
                       ["Fusarium", "Malassezia", "Talaromyces", "Mucor"])
    if genus in special:
        return float(dflt.get("intra_quantile_special", 0.95))
    return float(dflt.get("intra_quantile_default", 0.98))

def _tau_out_of_genus(genus: Optional[str], thresholds: Dict) -> float:
    base = thresholds.get("default", {})
    g = thresholds.get(f"genus:{genus}", {}) if genus else {}
    val = (
        g.get("tau_out_reject",
              g.get("tau_ood_reject",
                    base.get("tau_out_reject",
                             base.get("tau_ood_reject", 0.08))))
    )
    return float(val)



# ═══════════════════════════════════════════════════════════════════════
# [F] THRESHOLD SYSTEM — from v1, kept 100%
# ═══════════════════════════════════════════════════════════════════════

def _get_taus_for_key(genus: Optional[str], report_level: str, report_key: Optional[str], thresholds: Dict) -> Dict[str,float]:
    base = thresholds.get("default", {
        "tau_intraspecies": 0.015,
        "tau_interspecies": 0.026,
        "tau_complex": 0.05,
        "tau_species_low": 0.015,
        "tau_species_high": 0.026,
    })
    out = dict(base)

    if genus and f"genus:{genus}" in thresholds:
        g = thresholds[f"genus:{genus}"]
        for k in ("tau_intraspecies","tau_interspecies","tau_species_low","tau_species_high","tau_complex","tau_out_reject"):
            if k in g: out[k] = g[k]
            
    if report_level == "complex" and report_key and f"complex:{report_key}" in thresholds:
        cx = thresholds[f"complex:{report_key}"]
        if "tau_complex" in cx:
            out["tau_complex"] = cx["tau_complex"]

    tau_intra = out.get("tau_intraspecies", out.get("tau_species_low", 0.015))
    tau_inter = out.get("tau_interspecies", out.get("tau_species_high", 0.026))
    if tau_inter < tau_intra:
        tau_inter = tau_intra

    out["tau_intraspecies"] = float(tau_intra)
    out["tau_interspecies"] = float(tau_inter)
    out["tau_species_low"]  = float(tau_intra)
    out["tau_species_high"] = float(tau_inter)
    
    if "tau_out_reject" not in out and "tau_ood_reject" in out:
        out["tau_out_reject"] = float(out["tau_ood_reject"])
    if "tau_ood_reject" not in out and "tau_out_reject" in out:
        out["tau_ood_reject"] = float(out["tau_out_reject"])
    return out

# ═══════════════════════════════════════════════════════════════════════
# [G] EVALUATION (3-level) — from v1, kept 100%
# ═══════════════════════════════════════════════════════════════════════

def _select_pivot_genus(results: List[dict], top_n: int = 10) -> Optional[str]:
    if not results:
        return None
    genus_best_dist = {}
    for r in results[:top_n]:
        g = r.get("genus")
        if g:
            d = r["d_min"]
            genus_best_dist[g] = min(genus_best_dist.get(g, float("inf")), d)
    if not genus_best_dist:
        return results[0].get("genus")
    return min(genus_best_dist.items(), key=lambda x: x[1])[0]

def _evaluate_species_level(results: List[dict], thresholds: Dict, pivot_genus: str) -> dict:
    if not results:
        return {
            "identified": None, "k2p": float("nan"),
            "confidence_score": 0.0, "status": "no_candidate",
            "reason": "No species candidates"
        }
    
    best = results[0]
    species_name = best["species_key"]
    d1 = best["d_min"]
    genus = best["genus"]
    complex_name = best.get("complex_name")
    complex_note = best.get("complex_reporting_note")
    
    taus = _get_taus_for_key(genus, "species", species_name, thresholds)
    lo = float(taus.get("tau_species_low", 0.015))
    hi = float(max(taus.get("tau_species_high", 0.026), lo))
    
    if d1 <= lo:
        zone = "intra"; status = "identified"; base_conf = 0.95; thresh = lo
    elif d1 <= hi:
        zone = "inter"; status = "identified"; base_conf = 0.65; thresh = hi
    else:
        zone = "out"; status = "uncertain"; base_conf = 0.40; thresh = hi
    
    warnings_list = []
    sep_factor = 1.0
    
    if len(results) >= 2:
        d2 = results[1]["d_min"]
        delta = d2 - d1
        # Data-driven barcoding-gap cryptic test (#3): the margin to the
        # runner-up species must exceed the genus barcoding-gap width
        # (tau_interspecies - tau_intraspecies). If two species are separated by
        # less than the within/between gap, ITS lacks the resolution to tell
        # them apart (e.g. C. parapsilosis complex). Replaces the old hand-tuned
        # per-genus delta_min constants. A small floor avoids zero-width gaps
        # from noisy calibration.
        gap_floor = _env_float("ITS_CRYPTIC_GAP_FLOOR", "0.002")
        delta_min = max(gap_floor, hi - lo)
        if delta < delta_min:
            warnings_list.append(f"CRYPTIC(delta={delta:.4f}<gap={delta_min:.4f})")
            base_conf = min(base_conf, 0.60)
        sep_factor = min(1.0, delta / delta_min) if delta_min > 0 else 1.0

        # OPT-2 consensus-top-k gate (OPT-2 report,
        # 2026-08-28). Generalizes the single-runner-up cryptic test above
        # to a whole neighborhood: a species whose winning d1 was only pulled
        # low by ONE contaminated/mislabeled reference record can still beat
        # its single runner-up cleanly, yet be crowded by several OTHER
        # distinct species all sitting just as close -- exactly the pattern
        # behind known suspect-record WRONG calls (record audit,
        # 2026-08-27). Feature-flagged and OFF by default
        # (ITS_CONSENSUS_TOPK="0"): with the flag off this whole block is
        # unreachable and the function is byte-identical to before OPT-2
        # (verified: OPT-2 report, OPT-2.3).
        #
        # Deliberately reuses delta_min and the 0.60 cap already computed
        # above rather than introducing new hand-tuned constants -- see the
        # design memo (OPT-2.1) for why: the window size
        # also reuses _select_pivot_genus's existing top_n=10 convention
        # when ITS_CONSENSUS_TOPK is set without an explicit number.
        # NOTE on why this cannot just reuse the cryptic test's own trigger:
        # in a properly d_min-sorted `results` list, >=2 rivals within
        # delta_min of d1 mathematically FORCES results[1] (d2) to also be
        # one of them (d2 <= d3 <= ...), so "n_rivals>=2" always co-occurs
        # with the existing single-runner-up cryptic condition -- capping
        # base_conf again would be a silent no-op. The one thing this gate
        # can still change on top of cryptic is `status`: cryptic alone
        # leaves status="identified" (only confidence_score drops), which
        # still satisfies eligible_by_level["species"] downstream and can
        # still win Rule 3/4. Demoting status to "uncertain" here additionally
        # closes Rule 4 and marks the species ineligible for the abstain
        # gate's species-level fallback -- the concrete "ha status" the
        # design memo calls for, not just another confidence cap.
        consensus_topk = _env_int("ITS_CONSENSUS_TOPK", "0")
        if consensus_topk > 1:
            window = results[1:min(consensus_topk, len(results))]
            rivals = [r for r in window if (r["d_min"] - d1) < delta_min]
            if len(rivals) >= 2:
                warnings_list.append(f"CONSENSUS(n_rivals={len(rivals)})")
                base_conf = min(base_conf, 0.60)
                status = "uncertain"

    conf_score = base_conf * (0.6 + 0.4 * sep_factor)
    conf_score = min(1.0, max(0.0, conf_score))
    conf_tier = _conf_tier(conf_score, thresholds)

    out = {
        "identified": species_name, "k2p": d1,
        "confidence_score": round(conf_score * 100, 2),
        "confidence_tier": conf_tier, "status": status,
        "zone": zone, "threshold_used": thresh,
        "genus": genus, "complex_name": complex_name,
        "complex_reporting_note": complex_note,
        "warnings": warnings_list,
        "reason": f"SPECIES_{zone.upper()}" + (f";{';'.join(warnings_list)}" if warnings_list else "")
    }

    # Ambiguous-without-a-complex (#2): CRYPTIC means the runner-up is too
    # close for ITS to separate, but with no curated complex to fall back to
    # (complex_name is None) the decision ladder's Rule 6 has nothing between
    # "species" and "genus" -- the caller would otherwise see only a bare
    # genus call with no hint which named species were actually tied. Purely
    # additive: does not change zone/status/confidence or any existing field,
    # only attaches the tied candidates for the caller to show.
    if "CRYPTIC" in out["reason"] and not complex_name:
        tie_zone_width = max(_env_float("ITS_CRYPTIC_GAP_FLOOR", "0.002"), hi - lo)
        candidates = [
            {"species": r["species_key"], "k2p": r["d_min"], "genus": r["genus"]}
            for r in results
            if r["d_min"] - d1 <= tie_zone_width
        ][:5]
        out["ambiguous_candidates"] = candidates

    return out

def _cap_tau_complex(cx_tau: float, complex_name: Optional[str]) -> float:
    """Clamp a calibrated tau_complex to the absolute acceptance ceiling.

    tau_complex is calibrated as the 5th percentile of BETWEEN-species distances
    inside a complex, floored at the genus tau_interspecies (see cmd_calibrate).
    Nothing in that formula bounds it: if a complex is not tight in ITS terms,
    the quantile is large and the resulting tau accepts almost anything. The
    shipped database has exactly that case — complex:Candida_rugosa_cpx carries
    tau_complex = 0.1958, above ABSOLUTE_GENUS_MAX (0.12), so a query REJECTED at
    genus level for being too distant could still be "identified" at complex
    level. A complex is a subset of a genus; it can never be a looser gate than
    the genus containing it.

    Clamping happens at read time, in the evaluator, rather than in the stored
    thresholds: the calibrated value stays visible in models/thresholds.json for
    audit, and a rebuilt or user-supplied database gets the same protection
    without needing to be re-sanitised. Emits a warning (never an error, never a
    block) naming the complex and the original value, so a capped complex can be
    found in the logs when the reference set is later revised.
    """
    if not math.isfinite(cx_tau) or cx_tau <= ABSOLUTE_GENUS_MAX:
        return cx_tau
    warnings.warn(
        f"tau_complex for {complex_name or '<unnamed complex>'} "
        f"({cx_tau:.6f}) exceeds ABSOLUTE_GENUS_MAX ({ABSOLUTE_GENUS_MAX}); "
        f"capped to {ABSOLUTE_GENUS_MAX} for this evaluation. The complex is "
        f"not resolved by ITS at that distance — review its membership in the "
        f"reporting_map and re-calibrate.",
        stacklevel=2,
    )
    return float(ABSOLUTE_GENUS_MAX)

def _evaluate_complex_level(results: List[dict], thresholds: Dict, pivot_genus: str) -> dict:
    with_complex = [r for r in results if r.get("complex_name")]
    if not with_complex:
        return {
            "identified": None, "k2p": float("nan"),
            "confidence_score": 0.0, "status": "no_complex_candidates",
            "reason": "No species with complex membership found"
        }
    
    by_complex = defaultdict(list)
    for r in with_complex:
        by_complex[r["complex_name"]].append(r)
    
    best_cx_name = None; best_cx_d = float("inf"); best_cx_genus = None
    for cx_name, members in by_complex.items():
        d_min = min(m["d_min"] for m in members)
        if d_min < best_cx_d:
            best_cx_d = d_min; best_cx_name = cx_name; best_cx_genus = members[0]["genus"]
    
    taus = _get_taus_for_key(best_cx_genus, "complex", best_cx_name, thresholds)
    cx_tau = _cap_tau_complex(float(taus.get("tau_complex", 0.05)), best_cx_name)

    # The relaxed band is a DERIVED threshold and needs the same ceiling: with
    # cx_tau capped at 0.12, cx_tau * 1.3 is 0.156, so a query at K2P=0.15 would
    # still be accepted as "identified_relaxed" above a distance at which the
    # genus evaluator rejects outright. Capping only the base tau would leave the
    # hole it was added to close. Bites only when cx_tau > 0.0923; every complex
    # in the shipped set except the runaway one is far below that, so the normal
    # path is untouched.
    # B2.2 (roadmap 5.1.2): multiplier configurable via thresholds["default"]
    # .complex_relaxed_multiplier; falls back to the same 1.3 when the key is
    # absent (every thresholds.json shipped before this change), so this is
    # byte-identical unless a curator adds the key.
    relaxed_mult = float(_default_thr(thresholds).get("complex_relaxed_multiplier", 1.3))
    cx_tau_relaxed = min(cx_tau * relaxed_mult, ABSOLUTE_GENUS_MAX)

    if best_cx_d <= cx_tau:
        status = "identified"; base_conf = 0.88; thresh = cx_tau
    elif best_cx_d <= cx_tau_relaxed:
        status = "identified_relaxed"; base_conf = 0.73; thresh = cx_tau_relaxed
    else:
        status = "uncertain"; base_conf = 0.40; thresh = cx_tau
    
    if len(by_complex) >= 2:
        sorted_cx = sorted(
            [(cx, min(m["d_min"] for m in members)) for cx, members in by_complex.items()],
            key=lambda x: x[1]
        )
        delta = sorted_cx[1][1] - sorted_cx[0][1]
        sep_den = float(_default_thr(thresholds).get("sep_denominator_complex", 0.010))
        sep_factor = min(1.0, delta / sep_den) if sep_den > 0 else 1.0
    else:
        sep_factor = 1.0

    conf_score = base_conf * (0.7 + 0.3 * sep_factor)
    conf_score = min(1.0, max(0.0, conf_score))
    conf_tier = _conf_tier(conf_score, thresholds)
    
    members_info = [
        {"species": m["species_key"], "k2p": m["d_min"]}
        for m in sorted(by_complex[best_cx_name], key=lambda x: x["d_min"])[:3]
    ]

    # F2 (prebuild audit 2026-08-25): when status is "uncertain", best_cx_d
    # was already too far to trust (> cx_tau_relaxed) -- naming it and its
    # distance in "identified"/"k2p" made the CSV show a specific, often
    # taxonomically unrelated complex (e.g. a Talaromyces complex next to a
    # confidently-called Aspergillus species) as if it were a real
    # candidate. `status` already carries the "don't trust this" signal;
    # blanking identified/k2p here (same fields "identified"/"no_complex_
    # candidates" already uses above) removes the misleading specificity
    # without adding or renaming any CSV column.
    if status == "uncertain":
        return {
            "identified": None, "k2p": float("nan"),
            "confidence_score": round(conf_score * 100, 2),
            "confidence_tier": conf_tier, "status": status,
            "threshold_used": thresh, "members_evaluated": members_info,
            "reason": f"COMPLEX_{status.upper()}"
        }

    return {
        "identified": best_cx_name, "k2p": best_cx_d,
        "confidence_score": round(conf_score * 100, 2),
        "confidence_tier": conf_tier, "status": status,
        "threshold_used": thresh, "members_evaluated": members_info,
        "reason": f"COMPLEX_{status.upper()}"
    }

def _evaluate_genus_level(results: List[dict], pivot_genus: str, thresholds: Dict) -> dict:
    if not results:
        return {
            "identified": None, "k2p": float("nan"),
            "confidence_score": 0.0, "confidence_tier": "none",
            "status": "no_candidate", "threshold_used": float("nan"),
            "reason": "No genus candidates found"
        }
    
    same_genus = [r for r in results if r["genus"] == pivot_genus]
    if not same_genus:
        return {
            "identified": None, "k2p": float("nan"),
            "confidence_score": 0.0, "confidence_tier": "none",
            "status": "no_match", "threshold_used": float("nan"),
            "reason": "No matches in pivot genus"
        }
    
    d_min_genus = same_genus[0]["d_min"]
    tau_out = _tau_out_of_genus(pivot_genus, thresholds)
    
    # B2.2 (roadmap 5.1.2): multiplier configurable via thresholds["default"]
    # .genus_probable_multiplier; falls back to the same 1.2 when the key is
    # absent, so this is byte-identical unless a curator adds the key.
    probable_mult = float(_default_thr(thresholds).get("genus_probable_multiplier", 1.2))
    if d_min_genus < tau_out:
        status = "confirmed"; base_conf = 0.95
    elif d_min_genus < tau_out * probable_mult:
        status = "probable"; base_conf = 0.65
    else:
        status = "uncertain"; base_conf = 0.50

    if d_min_genus > ABSOLUTE_GENUS_MAX:
        return {
            "identified": None, "k2p": d_min_genus,
            "confidence_score": 0.0, "confidence_tier": "none",
            "status": "rejected_too_distant", "threshold_used": ABSOLUTE_GENUS_MAX,
            "reason": f"GENUS_REJECTED(d={d_min_genus:.4f} > {ABSOLUTE_GENUS_MAX})"
        }

    other_genera = {}
    for r in results:
        g = r["genus"]
        if g != pivot_genus:
            other_genera[g] = min(other_genera.get(g, float("inf")), r["d_min"])
    
    if other_genera:
        nearest_other = min(other_genera.values())
        delta = nearest_other - d_min_genus
        sep_den = float(_default_thr(thresholds).get("sep_denominator_genus", 0.020))
        sep_factor = min(1.0, delta / sep_den) if sep_den > 0 else 1.0
    else:
        sep_factor = 1.0

    conf_score = base_conf * (0.8 + 0.2 * sep_factor)
    conf_score = min(1.0, max(0.0, conf_score))
    conf_tier = _conf_tier(conf_score, thresholds)
    
    return {
        "identified": pivot_genus, "k2p": d_min_genus,
        "confidence_score": round(conf_score * 100, 2),
        "confidence_tier": conf_tier, "status": status,
        "threshold_used": tau_out,
        "reason": f"GENUS_{status.upper()}"
    }

# ═══════════════════════════════════════════════════════════════════════
# [H] DECISION LOGIC (6-rule) — from v1, kept 100%
# ═══════════════════════════════════════════════════════════════════════

# ═══════════════════════════════════════════════════════════════════════
# [G'] HYBRID DECISION RULE (rc9) -- the DEFAULT since v1.0-rc9 (T1)
# Reached unless ITS_DECISION_RULE=rc6. Steps 1-3b are the rc8
# all-close-matches rule (calibrate v3 spec §5, P0 Q1-Q3); steps 4-5 are the
# rc6 genus tier + isotonic abstain gate, called unchanged. With
# ITS_DECISION_RULE=rc6 the engine takes the rc6 path and is byte-identical to
# it (tests/golden_calls_rc6.json); the default path is pinned by golden_calls.json.
# ═══════════════════════════════════════════════════════════════════════

#: Re-exported from config: the hybrid rule is the default since v1.0-rc9;
#: ITS_DECISION_RULE=rc6 keeps the pre-rc9 cascade (config.decision_rule()).
DECISION_RULE_HYBRID = _DECISION_RULE_HYBRID
DECISION_RULE_RC6 = _DECISION_RULE_RC6

#: T3: a database whose thresholds file has no nn block runs the rc6 cascade
#: under the default (hybrid) rule; every call carries this prefix and warning.
RC6_FALLBACK_PREFIX = "RC6_FALLBACK_"
RC6_FALLBACK_WARNING = "thresholds without NN block — rc6 cascade used"

#: predicted_level emitted when the species radius holds several species that
#: no curated complex covers (P0 Q1: an *ITS species group*, never a complex).
#: A new level VALUE, not a new column: the 23 invariant columns are untouched.
LEVEL_SPECIES_GROUP = "species_group"

#: Clinical label attached to every species_group call (P0 Q2).
SPECIES_GROUP_LABEL = "ITS-unresolved"
#: Group names spell out at most this many epithets (P0 Q2); larger groups are
#: reported as "<Genus> (ITS group, n=k)" with the members in their own field.
SPECIES_GROUP_MAX_NAMED = 3
#: Epithet separator in a group name -- the slash is the existing clinical
#: convention (C. neoformans/gattii); a hyphen would read as a species name.
SPECIES_GROUP_NAME_SEP = "/"
#: Separator when the members' complex_reporting_note strings are merged.
SPECIES_GROUP_NOTE_SEP = "; "
#: Upper bound on the members whose reference records are pairwise aligned for
#: min_k2p_members; beyond it the figure is left None rather than paid for.
SPECIES_GROUP_MAX_PAIRWISE = 10

#: `species:<s>.state` values (calibrate_nn.resolvability). A species with no
#: block at all ("" -- rc6 thresholds file) or no congener in the DB
#: ("undetermined") is callable to species exactly as under rc8 step 2.
STATE_RESOLVABLE = "resolvable"
STATE_UNDETERMINED = "undetermined"
STATE_UNRESOLVABLE_IN_COMPLEX = "unresolvable_in_complex"
STATE_UNRESOLVABLE_UNCURATED = "unresolvable_uncurated"
SPECIES_CALLABLE_STATES = (STATE_RESOLVABLE, STATE_UNDETERMINED, "")


def display_name_for(level: str, name: Optional[str],
                     names: Optional[Dict[str, str]]) -> str:
    """D48-N1 Display_Name of a call: a species-level call takes the display_name
    of the names table (keyed by identity_binomial_mycobank, de Hoog 2023 naming,
    D26), e.g. Nakaseomyces_glabratus -> 'Candida glabrata (Nakaseomyces glabratus)';
    every other level, or a species missing from the table, or no table at all,
    gives the name with '_' -> ' '. No name (unknown, error) -> ''."""
    if not name:
        return ""
    if level == "species" and names and name in names:
        return names[name]
    return name.replace("_", " ")


#: run_query error message when every retrieved pair is refused (D48-E-3).
NO_COVERED_ALIGNMENT_MESSAGE = (
    f"No reference aligns over >= {COVERAGE_MIN_FRAC * 100:.0f} % of the shorter sequence "
    f"(coverage floor); check that the query is a fungal ITS1-5.8S-ITS2 sequence")


def _decision_rule_is_hybrid() -> bool:
    """True unless ITS_DECISION_RULE=rc6 (T1: hybrid is the default). A value
    that is neither rule exits with a named config error (config.decision_rule)."""
    return decision_rule() == DECISION_RULE_HYBRID


def _species_state(thresholds: Dict, species_key: Optional[str]) -> Dict:
    """`species:<key>` block written by `calibrate --method nn`; {} under rc6 files."""
    if not species_key:
        return {}
    return thresholds.get(f"species:{species_key}") or {}


def _epithet(species_key: str) -> str:
    """'Aspergillus_amstelodami' -> 'amstelodami'; a key without '_' is returned whole."""
    return species_key.split("_", 1)[1] if "_" in species_key else species_key


def _species_group_name(members: List[str]) -> str:
    """P0 Q2 naming. Epithets alphabetical, at most SPECIES_GROUP_MAX_NAMED spelled out.

    When the members do not share a genus (e.g. an identical ITS in two genera) the
    genus prefix is not factored out: each member is written in full so the name can
    never suggest a genus the query was not resolved to.
    """
    keys = sorted(set(members))
    genera = sorted({k.split("_", 1)[0] for k in keys})
    if len(genera) == 1:
        genus = genera[0]
        if len(keys) <= SPECIES_GROUP_MAX_NAMED:
            return f"{genus} " + SPECIES_GROUP_NAME_SEP.join(_epithet(k) for k in keys)
        return f"{genus} (ITS group, n={len(keys)})"
    if len(keys) <= SPECIES_GROUP_MAX_NAMED:
        return SPECIES_GROUP_NAME_SEP.join(k.replace("_", " ") for k in keys)
    return f"ITS group (n={len(keys)}; genera: {SPECIES_GROUP_NAME_SEP.join(genera)})"


def _min_k2p_among(sids: List[str], ref_db: Dict[str, str]) -> Optional[float]:
    """Smallest pairwise K2P between the member reference records that matched."""
    sids = [sid for sid in sids if sid in ref_db]
    if len(sids) < 2 or len(sids) > SPECIES_GROUP_MAX_PAIRWISE:
        return None
    best = float("inf")
    for i in range(len(sids)):
        for j in range(i + 1, len(sids)):
            _, xa, yb, _ = best_oriented_alignment(ref_db[sids[i]], ref_db[sids[j]])
            d = k2p_with_coverage(ref_db[sids[i]], ref_db[sids[j]], xa, yb)
            if math.isfinite(d) and d < best:
                best = d
    return best if math.isfinite(best) else None


def _decide_hybrid_fine(results: List[dict], thresholds: Dict, pivot_genus: Optional[str],
                        species_eval: Dict, complex_eval: Dict,
                        ref_db: Dict[str, str]) -> Optional[Dict]:
    """rc9 steps 1-3b (the rc8 fine tiers). Returns None when the query must fall
    through to the rc6 genus tier (steps 4-5), otherwise a dict with the primary
    call and, for species_group, its detail block.

    1.  S = species whose nearest reference lies within tau_species_high(pivot genus).
    2.  S = {s} and s callable (resolvable / undetermined / no block) -> species,
        zone intra/inter by tau_species_low.
    3.  every member of S in one curated complex c and d1 <= tau_complex(c), or
        S = {s} with s `unresolvable_in_complex` (its confusable partner sits inside
        the radius but was not retrieved) -> complex. The curated complex wins over
        a group name (P0 Q3).
    3b. S non-empty otherwise -> species_group over S (plus the recorded confusable
        partner when S = {s} is `unresolvable_uncurated`); label ITS-unresolved,
        min_k2p_members, and the members' complex notes merged.
    """
    best = results[0]
    s_key = best.get("species_key")
    d1 = best["d_min"]
    taus = _get_taus_for_key(pivot_genus, "species", s_key, thresholds)
    tau_sp = float(taus.get("tau_species_high", 0.026))
    tau_lo = float(taus.get("tau_species_low", tau_sp))
    # D48-E1 read-time clamp (same rule as tau_complex, invariant 4): a stored
    # species radius above ABSOLUTE_GENUS_MAX (pre-E1 calibrations) is cut to it.
    radius_capped = math.isfinite(tau_sp) and tau_sp > ABSOLUTE_GENUS_MAX
    if radius_capped:
        tau_sp = float(ABSOLUTE_GENUS_MAX)

    close = [r for r in results if r["d_min"] <= tau_sp]
    if not close:
        return None
    names = sorted({r.get("species_key") for r in close})
    state = _species_state(thresholds, s_key)
    st = state.get("state", "")
    recs: List[str] = []
    if radius_capped:
        recs.append("SPECIES_RADIUS_CAPPED")
    if state.get("single_reference"):
        recs.append("SINGLE_REFERENCE")
    if st == STATE_UNDETERMINED:
        recs.append("NO_CONGENER_IN_DB")

    # Step 2 -- one callable species inside the radius.
    if len(names) == 1 and st in SPECIES_CALLABLE_STATES:
        zone = "intra" if d1 <= tau_lo else "inter"
        if best.get("complex_name"):
            recs.append(f"Species belongs to {best['complex_name']}")
        return {"level": "species", "name": s_key,
                "conf": species_eval.get("confidence_score", 0.0),
                "reason": f"HYBRID_SPECIES_{zone.upper()}", "recs": recs}

    # Step 3 -- a curated complex covers every close match. With several species
    # inside the radius this is decided by membership; with a single species (step
    # 2 failed only because s is not resolvable) it is decided by s's state, so an
    # `unresolvable_uncurated` species is never hidden behind its own complex.
    cx = best.get("complex_name")
    all_in_cx = (bool(cx) and len(names) >= 2
                 and all(r.get("complex_name") == cx for r in close))
    alone_in_cx = bool(cx) and len(names) == 1 and st == STATE_UNRESOLVABLE_IN_COMPLEX
    if all_in_cx or alone_in_cx:
        cx_taus = _get_taus_for_key(pivot_genus, "complex", cx, thresholds)
        tau_cx = _cap_tau_complex(float(cx_taus.get("tau_complex", 0.05)), cx)
        if d1 <= tau_cx:
            recs.append(f"Close matches inside {cx}: " + ", ".join(names))
            return {"level": "complex", "name": cx,
                    "conf": complex_eval.get("confidence_score", 0.0),
                    "reason": "HYBRID_COMPLEX", "recs": recs}

    # Step 3b -- an ITS species group: several species, no complex covers them.
    members = list(names)
    if len(members) == 1 and st == STATE_UNRESOLVABLE_UNCURATED:
        partner = state.get("nearest_confusable")
        if partner and partner not in members:
            members.append(partner)
    members = sorted(members)
    notes: List[str] = []
    for r in close:
        note = r.get("complex_reporting_note")
        if note and note not in notes:
            notes.append(note)
    info = {
        "members": members,
        "label": SPECIES_GROUP_LABEL,
        "min_k2p_members": _min_k2p_among(
            [r["best_sid"] for r in close if r.get("best_sid")], ref_db),
        "note": SPECIES_GROUP_NOTE_SEP.join(notes) if notes else None,
    }
    recs.append(f"{SPECIES_GROUP_LABEL}: ITS cannot separate " + ", ".join(members))
    recs.append("Consider: LSU D1/D2, BenA, IGS, TEF1a")
    return {"level": LEVEL_SPECIES_GROUP, "name": _species_group_name(members),
            "conf": species_eval.get("confidence_score", 0.0),
            "reason": "HYBRID_SPECIES_GROUP", "recs": recs, "species_group": info}


def _rc6_genus_tier(genus_eval: Dict, dt: Dict[str, float]):
    """rc6 decision ladder rules 5 and 6, verbatim. Shared by the rc6 cascade (its
    tail) and by the hybrid rule (steps 4-5), so both paths run the same code."""
    recommendations: List[str] = []
    # Rule 5
    if (genus_eval["status"] in ["confirmed", "probable"] and
        genus_eval["confidence_score"] >= dt["conf_genus_low"] and
        genus_eval["status"] != "rejected_too_distant"):
        primary_level = "genus"
        primary_name = genus_eval["identified"]
        primary_conf = genus_eval["confidence_score"]
        if genus_eval["confidence_score"] >= dt["conf_genus_high"]:
            primary_reason = "OOD_GENUS_HIGH_CONFIDENCE"
            recommendations.append("Out-of-distribution")
            recommendations.append("Consider: LSU D1/D2, BenA, IGS, TEF1a")
        else:
            primary_reason = "OOD_GENUS_LOW_CONFIDENCE"
            recommendations.append("Low-confidence genus")
            recommendations.append("CRITICAL: BLAST required")
            recommendations.append("Check quality sequence")
    # Rule 6
    else:
        primary_level = "unknown"
        primary_name = None
        primary_conf = 0.0
        primary_reason = "ALL_LEVELS_FAILED"
        recommendations.append("No reliable identification at any level")
        recommendations.append("BLAST/Check quality sequence")
    return primary_level, primary_name, primary_conf, primary_reason, recommendations


def _get_decision_thresholds(thresholds: Dict) -> Dict[str, float]:
    base = thresholds.get("default", {})
    return {
        "conf_species_high": float(base.get("conf_species_high", 90.0)),
        "conf_species_moderate": float(base.get("conf_species_moderate", 75.0)),
        "conf_complex_min": float(base.get("conf_complex_min", 70.0)),
        "conf_genus_high": float(base.get("conf_genus_high", 75.0)),
        "conf_genus_low": float(base.get("conf_genus_low", 60.0)),
        "cryptic_gap_max": float(base.get("cryptic_gap_max", 15.0))
    }

def run_query(qid: str, qseq: str, ki: KmerIndex, ref_db: Dict[str,str],
              metadata: Dict[str,Dict], thresholds: Dict,
              reporting_rows: List[dict],  # unused, kept for signature compatibility
              top_k=50, reps=3, band=64, min_retr_score=0.0):
    """Identify one query sequence and return its decision record.

    The result carries two differently-shaped confidence numbers that must
    not be read as the same quantity:

    - ``confidence_score`` (on each of ``species``/``complex``/``genus``, and
      surfaced at top level as ``primary_confidence``): a heuristic percent
      derived from ``base_conf x sep_factor`` -- how cleanly the K2P distance
      falls inside its tau band relative to the runner-up. It is always
      present, has no probabilistic meaning, and is never calibrated at the
      species/complex/genus sub-level.
    - ``calibrated_confidence``: P(call is correct) in percent, from
      leave-one-out isotonic calibration (see calibrate.py); ``None`` when no
      calibration curve exists for that genus/level. Only computed for the
      primary call, not per sub-level.

    Both are percent-scale 0-100, which makes them easy to confuse in
    exports; callers presenting both to a user should label which is which
    (see cli.py CSV header names and app.py's confidence tooltips).
    """
    # OPT-5.1b: warning-only flag for an unusually short query, never used in
    # any verdict/confidence decision below. Threshold chosen from this DB's
    # own reference-length distribution (src/data/ref.fasta, n=3088: P1=289bp,
    # median=510bp, 0.6*median=306bp -- OPT-5, 2026-08-29)
    # and independently corroborated by OPT-4b's confirmed finding that a
    # 300bp window landing on the conserved 5.8S core produces deceptively
    # clean matches to the wrong genus (OPT-4b, 2026-08-29).
    q_len = len(qseq)
    short_query_warn_len = _env_int("ITS_SHORT_QUERY_WARN_LEN", "300")
    run_warnings: List[str] = []
    if q_len < short_query_warn_len:
        run_warnings.append(f"SHORT_QUERY(len={q_len}bp<{short_query_warn_len}bp)")

    ranked = ki.query(qseq, top_k=top_k)
    if not ranked:
        return {"status":"error","message":"No candidates from k-mer index","query_id":qid}
    if min_retr_score and ranked[0][1] < min_retr_score:
        return {"status":"error","message":f"Low top score {ranked[0][1]:.6f} < {min_retr_score:.6f}","query_id":qid}

    cand = []
    for sid, sc in ranked:
        if sid not in ref_db or sid not in metadata: continue
        m = metadata[sid]
        species_key = m["report_key"]  
        genus = m["genus_from_key"] or m["genus"]
        complex_name = m.get("complex_member_of") 
        prio = m.get("priority", 0)
        if not species_key or not genus: continue
        cand.append((sid, sc, species_key, genus, complex_name, prio))
        
    if not cand:
        return {"status": "error", "message": "No valid candidates"}

    # Per-species clinical note on complex status (optional column, see
    # metadata.py:build_metadata) -- looked up once here rather than threaded
    # through the bykey/repsel tuples below, so it can't perturb the
    # rep-selection or alignment logic those tuples drive.
    species_note = {}
    for sid, sc, species_key, genus, complex_name, prio in cand:
        if species_key not in species_note:
            note = metadata[sid].get("complex_reporting_note")
            if note:
                species_note[species_key] = note

    bykey = defaultdict(list)
    for sid, sc, species_key, genus, complex_name, prio in cand:
        bykey[species_key].append((prio, sc, sid, genus, complex_name))
    # Nearest-neighbor correctness (#1): align ALL retrieved members of each
    # species, not just the top-`reps` by retrieval score / TYPE priority.
    # Retrieval-score order ≠ K2P order, and TYPE-priority could push the truly
    # closest (e.g. a non-type isolate identical to the query) out of the top-k
    # slots — biasing d_min upward. `reps` is retained only as a floor for very
    # large species groups (cap to bound cost) via ITS_MAX_REPS (0 = no cap).
    max_reps = _env_int("ITS_MAX_REPS", "0")
    repsel = {}
    for species_key, rows in bykey.items():
        rows.sort(key=lambda x: (-x[0], -x[1]))
        keep = rows if max_reps <= 0 else rows[:max(max_reps, reps)]
        repsel[species_key] = [(sid, genus, cx) for (prio, sc, sid, genus, cx) in keep]

    # `band` is retained in the signature for backward compatibility but is no
    # longer used: align_semiglobal_banded is a full-matrix overlap DP, so the end
    # cell (na, nb) is always reachable regardless of the query/reference length
    # difference. (Phase 2 will reintroduce a length-offset banded aligner for
    # speed; until then there is no per-pair band to compute.)

    # Establish the query's strand ONCE, against the best-retrieved reference.
    # Strand is a property of the read, not of the reference it is compared to,
    # so testing both strands for every reference does the same work twice: the
    # verdict is identical each time. Probing the top hit (the closest candidate,
    # hence the widest score margin) and reusing it cuts alignment work ~2x.
    #
    # `probe_orientation` returns None when the margin is not decisive — a random
    # or wildly out-of-distribution query, where both strands are noise. Then
    # `orientation` stays None and every pair is tested both ways exactly as
    # before, so the fallback is the original behaviour, not a guess.
    orientation = None
    for _sid, _sc in ranked:
        if _sid in ref_db:
            orientation = probe_orientation(qseq, ref_db[_sid])
            break

    results = []
    for species_key, reps_list in repsel.items():
        if not reps_list: continue
        genus = reps_list[0][1]
        complex_name = reps_list[0][2]
        dists = []
        best_sid = None          # which reference actually achieved d_min
        best_d = float("inf")
        for sid, g, cx in reps_list:
            ref_seq = ref_db[sid]
            sc, xa, yb, _ = best_oriented_alignment(qseq, ref_seq,
                                                    orientation=orientation)
            d = k2p_with_coverage(qseq, ref_seq, xa, yb)
            if math.isfinite(d):
                dists.append(d)
                if d < best_d:
                    best_d, best_sid = d, sid
        if dists:
            results.append({
                "species_key": species_key, "genus": genus,
                "complex_name": complex_name, "d_min": min(dists),
                "d_list": dists, "n_reps": len(dists),
                # Report WHICH reference matched, not just the species name: users
                # need the accession (and whether it is type material) to judge and
                # to cite the call.
                "best_sid": best_sid,
                "complex_reporting_note": species_note.get(species_key),
            })

    if not results:
        # D48-E3/E-3: after the coverage floor this is where a non-ITS or
        # non-overlapping query ends up; say what to check, not "nan".
        return {"status": "error", "message": NO_COVERED_ALIGNMENT_MESSAGE}
    results.sort(key=lambda x: x['d_min'])
    pivot_genus = _select_pivot_genus(results, top_n=10)
    
    species_eval = _evaluate_species_level(results, thresholds, pivot_genus)
    complex_eval = _evaluate_complex_level(results, thresholds, pivot_genus) 
    genus_eval = _evaluate_genus_level(results, pivot_genus, thresholds)
    
    dt = _get_decision_thresholds(thresholds)  
    recommendations = []
    
    # Rule 1
    if (species_eval["status"] == "identified" and 
        species_eval["confidence_score"] >= dt["conf_species_high"] and
        "CRYPTIC" not in species_eval.get("reason", "")):
        primary_level = "species"
        primary_name = species_eval["identified"]
        primary_conf = species_eval["confidence_score"]
        primary_reason = "HIGH_CONFIDENCE_SPECIES"
        if species_eval.get("complex_name"):
            recommendations.append(f"Species belongs to {species_eval['complex_name']}")
    # Rule 2
    elif ("CRYPTIC" in species_eval.get("reason", "") and
          species_eval.get("complex_name") and
          complex_eval["status"] in ["identified", "identified_relaxed"]):
        primary_level = "complex"
        primary_name = complex_eval["identified"]
        primary_conf = complex_eval["confidence_score"]
        primary_reason = "CRYPTIC_SPECIES_COMPLEX"
        recommendations.append(
            f"Cryptic species: {species_eval['identified']} "
            f"(K2P={species_eval['k2p']:.4f}, {species_eval['confidence_score']:.1f}%)")
        recommendations.append("Complex-level identification recommended")
    # Rule 3
    elif (species_eval["confidence_score"] < dt["conf_species_high"] and
          species_eval.get("complex_name") and
          complex_eval["status"] in ["identified", "identified_relaxed"] and
          complex_eval["confidence_score"] >= dt["conf_species_moderate"]):
        primary_level = "complex"
        primary_name = complex_eval["identified"]
        primary_conf = complex_eval["confidence_score"]
        primary_reason = "SPECIES_UNCERTAIN_COMPLEX_AVAILABLE"
        recommendations.append(
            f"Likely species: {species_eval['identified']} "
            f"(K2P={species_eval['k2p']:.4f}, {species_eval['confidence_score']:.1f}%)")
    # Rule 4
    elif (species_eval["status"] == "identified" and
          species_eval["confidence_score"] >= dt["conf_species_moderate"]):
        primary_level = "species"
        primary_name = species_eval["identified"]
        primary_conf = species_eval["confidence_score"]
        primary_reason = "MODERATE_CONFIDENCE_SPECIES"
        if complex_eval["status"] in ["identified", "identified_relaxed"]:
            recommendations.append(
                f"Complex also available: {complex_eval['identified']} "
                f"({complex_eval['confidence_score']:.1f}%)")
    # Rules 5-6 (genus tier / unknown) -- shared with the hybrid rule below.
    else:
        (primary_level, primary_name, primary_conf, primary_reason,
         _tail_recs) = _rc6_genus_tier(genus_eval, dt)
        recommendations.extend(_tail_recs)

    # rc9: the hybrid rule REPLACES the outcome of rules 1-6 above, and only when
    # ITS_DECISION_RULE=hybrid. Written as an override rather than an if/else around
    # the rules so the default path is provably the same code as rc6 -- rules 1-6
    # have no side effects beyond `recommendations`, which is rebuilt here. Steps
    # 1-3b decide species / complex / species_group; when they do not fire, steps
    # 4-5 are the rc6 genus tier and the rc6 abstain gate, unchanged.
    hybrid = _decision_rule_is_hybrid()
    # T3: the hybrid rule needs the nn thresholds file (species:<s>.state, nn
    # radii). A database calibrated with --method quantile only (user-built DB,
    # older bundle) has no such block, so the engine takes the rc6 cascade for
    # THAT database, says so in `warnings`, and prefixes primary_reason. The
    # shipped nn file never triggers this; ITS_DECISION_RULE=rc6 is not a
    # fallback (no prefix): the rule was chosen, not substituted.
    rc6_fallback = hybrid and not _thresholds_are_nn(thresholds)
    if rc6_fallback:
        hybrid = False
        run_warnings.append(RC6_FALLBACK_WARNING)
    # Calibrated confidence = honest P(correct) per level, derived from
    # leave-one-out evidence (isotonic). None when the DB is uncalibrated.
    _evals = {"species": species_eval, "complex": complex_eval, "genus": genus_eval}
    cal_by_level = {
        lv: _calibrated_confidence(thresholds, lv, pivot_genus, ev.get("k2p"))
        for lv, ev in _evals.items() if ev.get("k2p") is not None
    }
    # Abstain gate: let the calibrated probability participate in the decision.
    # Below tau_abstain at the chosen level, demote to the finest coarser level
    # that is eligible AND passes; else "unknown". Disabled when uncalibrated.
    tau_abstain = _get_tau_abstain(thresholds)
    gate_abstain = True          # rc6: the gate sees every call
    species_group_info = None
    if hybrid:
        fine = _decide_hybrid_fine(results, thresholds, pivot_genus,
                                   species_eval, complex_eval, ref_db)
        # D48-E2: a hybrid species/complex call whose calibrated P(correct) is
        # below tau_abstain is discarded; steps 4-5 (rc6 genus tier) then run with
        # the gate on. species_group has no calibration curve and stays ungated.
        if (fine is not None and fine["level"] in ("species", "complex")
                and tau_abstain is not None
                and cal_by_level.get(fine["level"]) is not None
                and cal_by_level[fine["level"]] < tau_abstain * 100.0):
            fine = None
        if fine is not None:
            primary_level, primary_name = fine["level"], fine["name"]
            primary_conf, primary_reason = fine["conf"], fine["reason"]
            recommendations = list(fine["recs"])
            species_group_info = fine.get("species_group")
            gate_abstain = False  # steps 1-3b are the rc8 fine tiers, ungated
        else:
            (primary_level, primary_name, primary_conf, primary_reason,
             recommendations) = _rc6_genus_tier(genus_eval, dt)

    eligible_by_level = {
        "species": species_eval.get("status") == "identified",
        "complex": complex_eval.get("status") in ("identified", "identified_relaxed"),
        "genus": genus_eval.get("status") in ("confirmed", "probable"),
    }
    if (gate_abstain and tau_abstain is not None and primary_level in _LEVEL_ORDER
            and cal_by_level.get(primary_level) is not None):
        new_level = _abstain_downgrade(primary_level, cal_by_level,
                                       eligible_by_level, tau_abstain)
        if new_level != primary_level:
            if new_level == "unknown":
                primary_level = "unknown"; primary_name = None; primary_conf = 0.0
                primary_reason = "ABSTAIN_LOW_CALIBRATED_CONFIDENCE"
                recommendations.append(
                    f"Calibrated confidence below {tau_abstain*100:.0f}% at all "
                    f"eligible levels — no reliable call")
                recommendations.append("BLAST/Check quality sequence")
            else:
                _src = primary_level
                primary_level = new_level
                primary_name = _evals[new_level].get("identified")
                primary_conf = _evals[new_level].get("confidence_score", primary_conf)
                primary_reason = f"ABSTAIN_DOWNGRADED_{_src.upper()}_TO_{new_level.upper()}"
                recommendations.append(
                    f"Downgraded from {_src} (low calibrated confidence) to {new_level}")

    calibrated_conf = cal_by_level.get(primary_level) if primary_level in _LEVEL_ORDER else None

    # Transparency (#6): expose the nearest neighbour, the runner-up species, the
    # separation margin, and whether an ITS barcoding gap resolves the call — so
    # the user can audit borderline / cryptic-complex decisions directly.
    _nn = results[0]
    _runner = results[1] if len(results) >= 2 else None
    # The best-matching reference record itself (accession + strain + whether it is
    # type material), so a call can be audited and cited against a named voucher
    # rather than only a species label.
    _nn_sid = _nn.get("best_sid")
    _nn_meta = metadata.get(_nn_sid, {}) if _nn_sid else {}
    _nn_strain = (_nn_meta.get("strain") or "").strip()
    barcoding = {
        "nearest": _nn["species_key"], "nearest_k2p": _nn["d_min"],
        "nearest_ref": (extract_accession(_nn_sid) if _nn_sid else None),
        "nearest_strain": _nn_strain or None,
        "nearest_is_type": _is_type_strain(_nn_strain) if _nn_strain else False,
        "runner_up": (_runner["species_key"] if _runner else None),
        "runner_up_k2p": (_runner["d_min"] if _runner else float("nan")),
        "margin": ((_runner["d_min"] - _nn["d_min"]) if _runner else float("nan")),
        "gap_resolved": ("CRYPTIC" not in species_eval.get("reason", "")),
    }

    # B1.2 (roadmap 2.2): when the call lands no better than genus (or fails
    # entirely), name the nearest species anyway instead of only "BLAST/check
    # quality". `results` (every species retrieved, sorted by d_min) already
    # has everything needed -- this just surfaces the top few instead of
    # discarding them once a level decision is made. Deliberately absent
    # (None) once a species/complex call is reached: that decision is already
    # the answer, and a candidates list there would just be noise on the
    # common path. This is a different mechanism from `ambiguous_candidates`
    # above (a genuine K2P tie within the barcoding gap at species level) and
    # can appear alongside it -- one is "these are tied", this is "here is
    # what was nearby when nothing could be called".
    top_candidates = None
    if primary_level in ("genus", "unknown"):
        top_candidates = []
        for r in results[:5]:
            sid = r.get("best_sid")
            r_strain = (metadata.get(sid, {}).get("strain") or "").strip() if sid else ""
            top_candidates.append({
                "species": r["species_key"],
                "d_min": r["d_min"],
                "genus": r["genus"],
                "is_type": _is_type_strain(r_strain) if r_strain else False,
                "accession": extract_accession(sid) if sid else None,
            })

    if rc6_fallback:
        primary_reason = RC6_FALLBACK_PREFIX + primary_reason

    out = {
        "status": "success", "query_id": qid,
        "primary_level": primary_level, "primary_name": primary_name,
        "primary_confidence": primary_conf, "primary_reason": primary_reason,
        "calibrated_confidence": calibrated_conf,
        "species": species_eval, "complex": complex_eval,
        "genus": genus_eval, "pivot_genus": pivot_genus,
        "barcoding": barcoding,
        "recommendations": recommendations,
        # Convenience mirrors of species-level fields for callers that only
        # look at the top-level dict (e.g. CLI CSV writer, app.py) --
        # canonical values still live on `species`.
        "complex_reporting_note": species_eval.get("complex_reporting_note"),
        "ambiguous_candidates": species_eval.get("ambiguous_candidates"),
        "candidates": top_candidates,
        "warnings": run_warnings,
    }
    if hybrid:
        # Detail block for species_group calls (members, min_k2p_members, label,
        # note); None for every other level. The merged note also replaces the
        # top-level mirror so the CSV "Complex_Note" column shows it.
        out["species_group"] = species_group_info
        if species_group_info and species_group_info.get("note"):
            out["complex_reporting_note"] = species_group_info["note"]
    return out

def _calibrated_confidence(thresholds: Dict, level: str, genus: Optional[str],
                           d_min: float) -> Optional[float]:
    """Look up calibrated P(correct)·100 for a decision. Prefers a per-genus
    curve, falls back to the level-pooled curve, returns None if uncalibrated."""
    calib = thresholds.get("calibration")
    if not calib or not math.isfinite(d_min):
        return None
    if genus:
        pg = calib.get("per_genus", {}).get(f"{level}:{genus}")
        if _curve_is_usable(pg):
            p = _calib_predict(pg, d_min)
            if p is not None:
                return round(p * 100.0, 2)
    lv = calib.get("levels", {}).get(level)
    if _curve_is_usable(lv):
        p = _calib_predict(lv, d_min)
        if p is not None:
            return round(p * 100.0, 2)
    # No usable curve: report "not calibrated" rather than a number the curve
    # cannot support. Downstream, a None calibrated confidence makes the abstain
    # gate skip this level instead of trusting a constant.
    return None

_LEVEL_ORDER = ["species", "complex", "genus"]   # fine → coarse

def _get_tau_abstain(thresholds: Dict) -> Optional[float]:
    """Probability threshold below which a call is demoted. Active only when the
    database is calibrated (otherwise None = abstain disabled, back-compat)."""
    if "calibration" not in thresholds:
        return None
    env = os.getenv("ITS_TAU_ABSTAIN")      # explicit run override wins
    if env is not None:
        return _env_float("ITS_TAU_ABSTAIN", env)
    val = thresholds.get("default", {}).get("tau_abstain")
    return float(val) if val is not None else 0.5

def _abstain_downgrade(level: str, cal_by_level: Dict[str, Optional[float]],
                       eligible_by_level: Dict[str, bool],
                       tau_abstain: Optional[float]) -> str:
    """If the chosen level's calibrated confidence is below tau_abstain, fall
    back to the finest *coarser* level that is eligible AND passes the
    threshold; otherwise 'unknown'. Returns the (possibly unchanged) level.

    tau_abstain is a probability in [0,1]; calibrated confidences are percentages.
    """
    if tau_abstain is None or level not in _LEVEL_ORDER:
        return level
    cutoff = tau_abstain * 100.0
    for i in range(_LEVEL_ORDER.index(level), len(_LEVEL_ORDER)):
        lv = _LEVEL_ORDER[i]
        cal = cal_by_level.get(lv)
        if cal is None:
            continue
        if eligible_by_level.get(lv) and cal >= cutoff:
            return lv
    return "unknown"

# ═══════════════════════════════════════════════════════════════════════
# QC HELPERS (from v3, for build-database)
# ═══════════════════════════════════════════════════════════════════════


def _thresholds_are_nn(thr: Dict) -> bool:
    """True for a file written by `calibrate --method nn` (S1.2 `method` block)."""
    return ((thr or {}).get("method") or {}).get("name") == "nn"


def _sanitize_tau_out(thr):
    # rc9: under the hybrid rule with nn thresholds the genus radius comes from the
    # evidence (design invariant 9); the env floor/cap/margin below are rc6
    # quantile-era knobs and are not read. rc6 files carry no `method` block, so
    # the rc6 path is unchanged.
    if _thresholds_are_nn(thr) and _decision_rule_is_hybrid():
        return thr
    cap = _env_float("ITS_TAU_OUT_CAP", "0.12")
    floor = _env_float("ITS_TAU_OUT_FLOOR", "0.06")
    margin = _env_float("ITS_TAU_OUT_MARGIN_DELTA", "0.012")

    d = thr.setdefault("default", {})
    d_val = d.get("tau_out_reject", d.get("tau_ood_reject", 0.08))
    d["tau_out_reject"] = float(d_val)
    d["tau_ood_reject"] = float(d_val)

    for k, v in list(thr.items()):
        if not k.startswith("genus:"): continue
        hi = v.get("tau_interspecies",
                   v.get("tau_species_high",
                         thr.get("default",{}).get("tau_interspecies", 0.026)))
        raw = v.get("tau_out_reject",
                    v.get("tau_ood_reject",
                          thr.get("default",{}).get("tau_out_reject",
                                                   thr.get("default",{}).get("tau_ood_reject", 0.08))))
        soft_floor = hi + max(0.010, margin)
        t = min(cap, max(floor, soft_floor, float(raw)))
        v["tau_out_reject"] = float(t)
        v["tau_ood_reject"] = float(t)
    return thr
