"""calibrate v3 — nearest-neighbour thresholds per genus / complex / genus tier.

New module. `calibrate.py` and `cmd_calibrate` are NOT touched: `--method quantile`
keeps the rc6 behaviour bit-for-bit, `--method nn` routes here.

What this implements
--------------------
the calibrate v3 engine specification, sections 1-3, as amended by the
pre-registered rc8 decisions:

* **§1 evidence** — four nearest-neighbour distances per record: `d_con` (same species),
  `d_cx` (different species, same curated complex), `d_het` (same genus, outside the
  complex), `d_gen` (different genus). Within a genus every pair is aligned; across
  genera the k-mer index supplies `N_OUT_GENUS_CANDIDATES` candidates which are then
  aligned. Deterministic: no sampling, no seed, candidates re-sorted by `(-score, id)`.
* **§2 thresholds** — one `fit_tau(pos, neg, lam)` for all three tiers.
* **§2-a / §2-b** — no pooling and no `kappa`: a unit with `n > 0` uses its own fit; a
  unit with `n = 0` inherits the median of its own tier. `tau_high` is placed *inside the
  observed gap*: `t_lo + (t_hi - t_lo) / (1 + lam)`.
* **§2-c.a** — monotonicity by *upward cumulative maximum*, not PAVA. Only the upper
  tiers are raised; the species radius is never widened by the constraint. PAVA was
  rejected because pooling blocks drags the lower tier up, which silently widens the
  species-calling radius on purely geometric grounds.
* **§2-c.b** — the genus tier keeps both `tau_genus_raw` and the capped `tau_genus`;
  callers raise `GENUS_RADIUS_CAPPED` when they differ.
* **§3** — per-species resolvability decided by *radius*, not by nearest neighbour,
  because `evaluate` decides by radius (all close matches). Four states.

Named constants — no bare numbers in the function bodies, and no K2P literal anywhere in
this module except `ABSOLUTE_GENUS_MAX`, which is imported from `config` and is a safety
invariant rather than a calibration parameter (design invariant 9):

``DEFAULT_LAMBDA``            cost of a wrong call relative to a missed one (2 = a wrong
                              call is twice as expensive), used both inside ``E(t)`` and
                              as the ``1 + lam`` denominator of the gap position.
``DEFAULT_N_BOOT``            bootstrap resamples for the one-SE rule and the CI.
``DEFAULT_SEED``              seed for that bootstrap.
``CI_ALPHA``                  1 - coverage of the reported bootstrap interval.
``N_OUT_GENUS_CANDIDATES``    out-of-genus candidates aligned per record (spec §1).
``TOP_K_INDEX``               candidates pulled from the k-mer index before the genus
                              filter; must leave ``N_OUT_GENUS_CANDIDATES`` after it.
``EVIDENCE_SUFFIX``           filename suffix of the per-record evidence cache.
``PAIR_MIN_SUFFIX``           filename suffix of the species-pair minima cache.
``TIER_SPECIES`` / ``TIER_COMPLEX`` / ``TIER_GENUS``  tier names, ordered low to high.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import logging
import math
import os
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from barcodeid.align import K2P_SEMANTICS, best_oriented_alignment, k2p_from_pairwise
from barcodeid.calibrate import _finite_k2p_pair, _partition_references
from barcodeid.config import ABSOLUTE_GENUS_MAX, DEFAULT_IDENTIFY_BAND
from barcodeid.io_fasta import _sha256_file, extract_accession, get_ref_basename

logger = logging.getLogger(__name__)

DEFAULT_LAMBDA: float = 2.0
DEFAULT_N_BOOT: int = 200
DEFAULT_SEED: int = 0
CI_ALPHA: float = 0.05
N_OUT_GENUS_CANDIDATES: int = 20
TOP_K_INDEX: int = 300
EVIDENCE_SUFFIX: str = "_nn_evidence.csv.gz"
PAIR_MIN_SUFFIX: str = "_nn_species_pairs.csv.gz"
#: Cache header lines. Both caches are keyed by the reference FASTA AND the
#: reporting map: `complex`, `d_cx`/`d_het` (and hence every complex- and
#: genus-tier fit) depend on the curated complex labels, so a re-curated map
#: over the same sequences must invalidate them (rc9 D0; S1.1 keyed the FASTA
#: only, which silently reused the labels of an earlier database build).
CACHE_HDR_REF_SHA: str = "# ref_sha256="
#: The map key is sha256 of the reporting map re-serialised without its free-text note column
#: (MAP_KEY_IGNORED_COLUMN): a reworded note leaves every label the evidence uses unchanged, so it must not
#: cost a recomputation. Caches keyed by the whole map file carry LEGACY_HDR_MAP_SHA and are recomputed once.
CACHE_HDR_MAP_SHA: str = "# map_key_sha256="
LEGACY_HDR_MAP_SHA: str = "# map_sha256="
MAP_KEY_IGNORED_COLUMN: str = "complex_reporting_note"
#: Third header line (D48-E3): the K2P definition the evidence was computed with
#: (align.K2P_SEMANTICS). A cache without it, or with another value, is a miss.
CACHE_HDR_K2P: str = "# k2p_semantics="

TIER_SPECIES: str = "species"
TIER_COMPLEX: str = "complex"
TIER_GENUS: str = "genus"
TIER_ORDER: Tuple[str, str, str] = (TIER_SPECIES, TIER_COMPLEX, TIER_GENUS)

EVIDENCE_FIELDS: Tuple[str, ...] = (
    "record_id", "accession", "species", "complex", "genus",
    "d_con", "d_cx", "d_het", "d_gen")


# ── §1 evidence ────────────────────────────────────────────────────────────
def evidence_cache_path(ref_fasta: str) -> str:
    return os.path.join(os.path.dirname(os.path.abspath(ref_fasta)),
                        get_ref_basename(ref_fasta) + EVIDENCE_SUFFIX)


def pair_min_cache_path(ref_fasta: str) -> str:
    return os.path.join(os.path.dirname(os.path.abspath(ref_fasta)),
                        get_ref_basename(ref_fasta) + PAIR_MIN_SUFFIX)


def reporting_map_path(ref_fasta: str) -> str:
    """The `<ref>_reporting_map.csv` the engine reads next to `ref_fasta`."""
    return os.path.join(os.path.dirname(os.path.abspath(ref_fasta)),
                        get_ref_basename(ref_fasta) + "_reporting_map.csv")


def _map_key(map_path: str) -> str:
    """sha256 of the reporting map without MAP_KEY_IGNORED_COLUMN, re-serialised as CSV with LF line ends."""
    with open(map_path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh))
    keep = [i for i, c in enumerate(rows[0]) if c != MAP_KEY_IGNORED_COLUMN] if rows else []
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    for r in rows:
        w.writerow([r[i] if i < len(r) else "" for i in keep])
    return hashlib.sha256(buf.getvalue().encode("utf-8")).hexdigest()


def _cache_keys(ref_fasta: str) -> Tuple[str, str]:
    """(sha256(ref.fasta), map key of <ref>_reporting_map.csv); "" when the map is absent."""
    map_path = reporting_map_path(ref_fasta)
    map_key = _map_key(map_path) if os.path.exists(map_path) else ""
    return _sha256_file(ref_fasta), map_key


def _open_cache_for_writing(path: str):
    """Text handle on a gzip file with MTIME 0, so equal content gives byte-identical cache files."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), encoding="utf-8", newline="\n")


def _write_cache_header(fh, ref_sha: str, map_sha: str) -> None:
    fh.write(CACHE_HDR_REF_SHA + ref_sha + "\n")
    fh.write(CACHE_HDR_MAP_SHA + map_sha + "\n")
    fh.write(CACHE_HDR_K2P + K2P_SEMANTICS + "\n")


def _cache_header_matches(fh, path: str, ref_sha: str, map_sha: str) -> bool:
    """Consume the three header lines; False (with a log line) when a key differs,
    the file predates the map key (S1.1 layout, one header line) or the K2P
    semantics line (pre-D48-E3 layout, two header lines)."""
    line1 = fh.readline().strip()
    if not line1.startswith(CACHE_HDR_REF_SHA) or line1[len(CACHE_HDR_REF_SHA):] != ref_sha:
        logger.warning("cache invalidated: %s was built on a different ref.fasta "
                       "(ref sha %s); recomputing", path, line1[len(CACHE_HDR_REF_SHA):][:12])
        return False
    line2 = fh.readline().strip()
    if line2.startswith(LEGACY_HDR_MAP_SHA):
        logger.warning("cache invalidated: %s is keyed by the whole reporting map file (note column "
                       "included); recomputing", path)
        return False
    if not line2.startswith(CACHE_HDR_MAP_SHA):
        logger.warning("cache invalidated: %s has no map sha (pre-rc9 layout, keyed by "
                       "ref.fasta only); recomputing", path)
        return False
    if line2[len(CACHE_HDR_MAP_SHA):] != map_sha:
        logger.warning("cache invalidated: map key %s != current reporting map key %s (%s); "
                       "recomputing", line2[len(CACHE_HDR_MAP_SHA):][:12], map_sha[:12], path)
        return False
    line3 = fh.readline().strip()
    if line3 != CACHE_HDR_K2P + K2P_SEMANTICS:
        logger.warning("cache invalidated: %s was computed under K2P semantics %r, not %r "
                       "(coverage rule); recomputing", path,
                       line3[len(CACHE_HDR_K2P):] if line3.startswith(CACHE_HDR_K2P) else None,
                       K2P_SEMANTICS)
        return False
    return True


def _write_pair_min(path: str, pair_min: Dict[Tuple[str, str], float],
                    ref_sha: str, map_sha: str) -> None:
    with _open_cache_for_writing(path) as fh:
        _write_cache_header(fh, ref_sha, map_sha)
        fh.write("species_a,species_b,min_k2p\n")
        for (a, b) in sorted(pair_min):
            fh.write("%s,%s,%s\n" % (a.replace(",", ";"), b.replace(",", ";"),
                                      repr(pair_min[(a, b)])))


def load_species_pair_minima(ref_fasta: str) -> Optional[Dict[Tuple[str, str], float]]:
    """Exact minimum K2P between every pair of species sharing a genus.

    Written by `compute_nn_evidence` in the same pass that aligns the within-genus pairs,
    because the per-record evidence alone cannot reconstruct it: `d_cx`/`d_het` are
    minima over partners and drop the partner identity. `resolvability` needs the pair
    matrix to apply the *all close matches* radius rule of spec §3.
    """
    path = pair_min_cache_path(ref_fasta)
    if not os.path.exists(path):
        return None
    ref_sha, map_sha = _cache_keys(ref_fasta)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        if not _cache_header_matches(fh, path, ref_sha, map_sha):
            return None
        fh.readline()
        out: Dict[Tuple[str, str], float] = {}
        for line in fh:
            a, b, d = line.rstrip("\n").split(",")
            out[(a, b)] = float(d)
    return out


def _write_evidence(path: str, rows: List[dict], ref_sha: str, map_sha: str) -> None:
    with _open_cache_for_writing(path) as fh:
        _write_cache_header(fh, ref_sha, map_sha)
        fh.write(",".join(EVIDENCE_FIELDS) + "\n")
        for r in rows:
            fh.write(",".join(_fmt(r.get(k)) for k in EVIDENCE_FIELDS) + "\n")


def _fmt(v) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    if isinstance(v, float):
        return repr(v)
    return str(v).replace(",", ";")


def _read_evidence(path: str, ref_sha: str, map_sha: str) -> Optional[List[dict]]:
    """Return the cached table, or None when it is absent or built on another DB
    (a different ref.fasta OR a different reporting map)."""
    if not os.path.exists(path):
        return None
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        if not _cache_header_matches(fh, path, ref_sha, map_sha):
            return None
        cols = fh.readline().rstrip("\n").split(",")
        rows: List[dict] = []
        for line in fh:
            vals = line.rstrip("\n").split(",")
            row = dict(zip(cols, vals))
            for k in ("d_con", "d_cx", "d_het", "d_gen"):
                row[k] = float(row[k]) if row.get(k) else None
            rows.append(row)
    return rows


def _min_or_none(values: Iterable[Optional[float]]) -> Optional[float]:
    finite = [v for v in values if v is not None and math.isfinite(v)]
    return min(finite) if finite else None


def compute_nn_evidence(ref_db: Dict[str, str], meta: Dict[str, dict],
                        band: int = DEFAULT_IDENTIFY_BAND,
                        kmer_index=None, ref_fasta: Optional[str] = None,
                        use_cache: bool = True) -> List[dict]:
    """Spec §1: the four nearest-neighbour distances for every reference record.

    Within a genus every pair is aligned (the exhaustive part); across genera only
    ``N_OUT_GENUS_CANDIDATES`` candidates from `kmer_index` are aligned, which is enough
    because only the minimum is needed. `d_gen` is left as None when no index is given.

    The result is cached next to `ref_fasta` and keyed by sha256(ref.fasta) AND
    sha256(<ref>_reporting_map.csv): a changed database OR a re-curated map invalidates
    the cache instead of silently reusing it (design invariant 8; rc9 D0).
    """
    ref_sha, map_sha = _cache_keys(ref_fasta) if ref_fasta else ("", "")
    cache = evidence_cache_path(ref_fasta) if ref_fasta else None
    if use_cache and cache:
        cached = _read_evidence(cache, ref_sha, map_sha)
        if cached is not None:
            logger.info("nn evidence: reusing cache %s (%d records)", cache, len(cached))
            return cached

    _, by_genus_species, _ = _partition_references(meta)
    genus_of: Dict[str, str] = {}
    for rid, m in meta.items():
        ge = m.get("genus_from_key") or m.get("genus")
        if ge:
            genus_of[rid] = ge
    by_genus: Dict[str, List[str]] = {}
    for rid, ge in genus_of.items():
        by_genus.setdefault(ge, []).append(rid)

    con: Dict[str, List[float]] = {rid: [] for rid in genus_of}
    cx: Dict[str, List[float]] = {rid: [] for rid in genus_of}
    het: Dict[str, List[float]] = {rid: [] for rid in genus_of}
    pair_min: Dict[Tuple[str, str], float] = {}

    for genus in sorted(by_genus):
        members = sorted(by_genus[genus])
        for i, a in enumerate(members):
            ma = meta[a]
            for b in members[i + 1:]:
                mb = meta[b]
                d = _finite_k2p_pair(ref_db[a], ref_db[b], band=band)
                if d is None:
                    continue
                if ma.get("report_key") == mb.get("report_key"):
                    con[a].append(d)
                    con[b].append(d)
                elif (ma.get("complex_member_of")
                      and ma.get("complex_member_of") == mb.get("complex_member_of")):
                    cx[a].append(d)
                    cx[b].append(d)
                else:
                    het[a].append(d)
                    het[b].append(d)
                sa, sb = ma.get("report_key"), mb.get("report_key")
                if sa and sb and sa != sb:
                    key = (sa, sb) if sa <= sb else (sb, sa)
                    if d < pair_min.get(key, float("inf")):
                        pair_min[key] = d

    gen: Dict[str, Optional[float]] = {rid: None for rid in genus_of}
    if kmer_index is not None:
        for rid in sorted(genus_of):
            gen[rid] = _nearest_other_genus(rid, ref_db, genus_of, kmer_index, band)

    rows: List[dict] = []
    for rid in sorted(genus_of):
        m = meta[rid]
        rows.append({
            "record_id": rid, "accession": extract_accession(rid),
            "species": m.get("report_key", ""),
            "complex": m.get("complex_member_of") or "",
            "genus": genus_of[rid],
            "d_con": _min_or_none(con[rid]), "d_cx": _min_or_none(cx[rid]),
            "d_het": _min_or_none(het[rid]), "d_gen": gen[rid]})
    if cache:
        _write_evidence(cache, rows, ref_sha, map_sha)
        _write_pair_min(pair_min_cache_path(ref_fasta), pair_min, ref_sha, map_sha)
        logger.info("nn evidence: wrote %s (%d records) and %d species pairs",
                    cache, len(rows), len(pair_min))
    return rows


def _nearest_other_genus(rid: str, ref_db: Dict[str, str], genus_of: Dict[str, str],
                         kmer_index, band: int) -> Optional[float]:
    ranked = kmer_index.query(ref_db[rid], top_k=TOP_K_INDEX)
    ranked = sorted(ranked, key=lambda t: (-t[1], t[0]))
    own = genus_of.get(rid)
    cands = [sid for sid, _ in ranked
             if sid != rid and genus_of.get(sid) != own][:N_OUT_GENUS_CANDIDATES]
    return _min_or_none(_finite_k2p_pair(ref_db[rid], ref_db[s], band=band)
                        for s in cands)


# ── §2 fit_tau ─────────────────────────────────────────────────────────────
def _e_curve(pos: Sequence[float], neg: Sequence[float], lam: float,
             grid: Sequence[float]) -> List[float]:
    """E(t) = #{pos > t} + lam * #{neg <= t}."""
    import bisect
    out = []
    for t in grid:
        n_pos_le = bisect.bisect_right(pos, t)
        n_neg_le = bisect.bisect_right(neg, t)
        out.append((len(pos) - n_pos_le) + lam * n_neg_le)
    return out


def fit_tau(pos: Sequence[Optional[float]], neg: Sequence[Optional[float]],
            lam: float = DEFAULT_LAMBDA, n_boot: int = DEFAULT_N_BOOT,
            seed: int = DEFAULT_SEED) -> dict:
    """Spec §2 plus amendment §2-b, for one unit at one tier.

    `pos` and `neg` are per-record and aligned: element *i* is the positive and the
    negative evidence of the same record, so the bootstrap resamples records (the unit
    of evidence the spec names) rather than distances.

    Returns `tau_low` (largest threshold with zero false positives), `tau_high_one_se`
    (the one-SE plateau edge), the gap geometry `t_lo` / `t_hi`, and `tau_high` placed at
    `t_lo + (t_hi - t_lo) / (1 + lam)`. When the two distributions overlap there is no
    observed gap, `t_hi == t_lo`, and `tau_high` degenerates to the one-SE value.
    """
    import random

    p_all = list(pos)
    n_all = list(neg)
    p = sorted(v for v in p_all if v is not None and math.isfinite(v))
    n = sorted(v for v in n_all if v is not None and math.isfinite(v))
    empty = {"tau_low": None, "tau_high": None, "tau_high_one_se": None,
             "t_lo": None, "t_hi": None, "gap_width": None, "ci_low": None,
             "ci_high": None, "emin": None, "se": None, "n": len(p_all),
             "n_pos": len(p), "n_neg": len(n), "degenerate": True}
    if not p and not n:
        return empty

    grid = sorted(set(p) | set(n))
    e = _e_curve(p, n, lam, grid)
    emin = min(e)
    tau_low = _tau_low(p, n, grid)

    rng = random.Random(seed)
    idx_n = len(p_all)
    boot_min: List[float] = []
    boot_tau: List[float] = []
    for _ in range(n_boot):
        idx = [rng.randrange(idx_n) for _ in range(idx_n)]
        pb = sorted(v for v in (p_all[i] for i in idx)
                    if v is not None and math.isfinite(v))
        nb = sorted(v for v in (n_all[i] for i in idx)
                    if v is not None and math.isfinite(v))
        eb = _e_curve(pb, nb, lam, grid)
        mb = min(eb)
        boot_min.append(mb)
        boot_tau.append(_largest_within(grid, eb, mb))
    se = _stdev(boot_min)
    tau_one_se = _largest_within(grid, e, emin + se)
    ci_low, ci_high = _percentiles(boot_tau, CI_ALPHA / 2.0, 1.0 - CI_ALPHA / 2.0)

    in_plateau = [v for v in p if v <= tau_one_se]
    t_lo = in_plateau[-1] if in_plateau else tau_one_se
    above = [v for v in n if v > t_lo]
    t_hi = above[0] if above else t_lo
    gap = t_hi - t_lo
    return {"tau_low": tau_low, "tau_high": t_lo + gap / (1.0 + lam),
            "tau_high_one_se": tau_one_se, "t_lo": t_lo, "t_hi": t_hi,
            "gap_width": gap, "ci_low": ci_low, "ci_high": ci_high,
            "emin": emin, "se": se, "n": len(p_all), "n_pos": len(p),
            "n_neg": len(n), "degenerate": gap <= 0.0}


def _tau_low(p: Sequence[float], n: Sequence[float], grid: Sequence[float]) -> float:
    """Largest grid point with zero false positives — the lower edge of the gap."""
    if not n:
        return grid[-1]
    ok = [t for t in grid if t < n[0]]
    return ok[-1] if ok else 0.0


def _largest_within(grid: Sequence[float], e: Sequence[float], budget: float) -> float:
    hits = [t for t, v in zip(grid, e) if v <= budget]
    return hits[-1] if hits else grid[0]


def _stdev(vals: Sequence[float]) -> float:
    if len(vals) < 2:
        return 0.0
    mean = sum(vals) / len(vals)
    return math.sqrt(sum((v - mean) ** 2 for v in vals) / (len(vals) - 1))


def _percentiles(vals: Sequence[float], lo: float, hi: float) -> Tuple[float, float]:
    if not vals:
        return (float("nan"), float("nan"))
    s = sorted(vals)
    def _at(q: float) -> float:
        pos = q * (len(s) - 1)
        i = int(math.floor(pos))
        j = min(i + 1, len(s) - 1)
        return s[i] + (s[j] - s[i]) * (pos - i)
    return (_at(lo), _at(hi))


# ── §2 hierarchy, §2-b fallback, §2-c monotonicity ─────────────────────────
def _tier_arrays(rows: List[dict], tier: str) -> Tuple[List, List]:
    if tier == TIER_SPECIES:
        return ([r["d_con"] for r in rows],
                [_min_or_none((r["d_cx"], r["d_het"])) for r in rows])
    if tier == TIER_COMPLEX:
        return ([_min_or_none((r["d_con"], r["d_cx"])) for r in rows],
                [r["d_het"] for r in rows])
    if tier == TIER_GENUS:
        return ([_min_or_none((r["d_con"], r["d_cx"], r["d_het"])) for r in rows],
                [r["d_gen"] for r in rows])
    raise ValueError("unknown tier: %r" % (tier,))


def _median(vals: Sequence[float]) -> Optional[float]:
    finite = sorted(v for v in vals if v is not None and math.isfinite(v))
    if not finite:
        return None
    mid = len(finite) // 2
    return finite[mid] if len(finite) % 2 else (finite[mid - 1] + finite[mid]) / 2.0


def fit_hierarchy(evidence: List[dict], meta: Dict[str, dict],
                  lam: float = DEFAULT_LAMBDA) -> dict:
    """Per-genus and per-complex thresholds; no pooling and no `kappa` (§2-b.1).

    Species tier (D48-E1): the radius is the observed within-species spread `t_lo` (the
    one-SE plateau edge), without the `gap / (1 + lam)` extension into the gap. A unit with
    no observed spread (`n_pos == 0` or `t_lo == 0`) takes `tier_median[species]`, the
    median `t_lo` over units with `n_pos > 0`, `n_neg > 0` and `t_lo > 0`, and is flagged
    `species_radius_inherited`. The radius is then clamped to `ABSOLUTE_GENUS_MAX` and
    flagged `species_radius_capped`. D59-1: `tau_species_low` is the fitted `tau_low` clamped
    to that radius (`evaluate` zones intra/inter by it), flagged `species_low_clamped`.

    Complex and genus tiers: a unit with `n = 0` inherits the median of its own tier.
    Monotonicity is enforced by the upward cumulative maximum of §2-c.a, so the species
    radius is never widened. The genus tier is reported both raw and capped at
    `ABSOLUTE_GENUS_MAX` (§2-c.b).
    """
    by_genus: Dict[str, List[dict]] = {}
    by_complex: Dict[str, List[dict]] = {}
    complex_parent: Dict[str, str] = {}
    for r in evidence:
        by_genus.setdefault(r["genus"], []).append(r)
        if r["complex"]:
            by_complex.setdefault(r["complex"], []).append(r)
            complex_parent.setdefault(r["complex"], r["genus"])

    fits: Dict[str, Dict[str, dict]] = {TIER_SPECIES: {}, TIER_GENUS: {},
                                        TIER_COMPLEX: {}}
    for genus in sorted(by_genus):
        for tier in (TIER_SPECIES, TIER_GENUS):
            p, n = _tier_arrays(by_genus[genus], tier)
            fits[tier][genus] = fit_tau(p, n, lam)
    for cx in sorted(by_complex):
        p, n = _tier_arrays(by_complex[cx], TIER_COMPLEX)
        fits[TIER_COMPLEX][cx] = fit_tau(p, n, lam)

    fallback = {t: _median([f["tau_high"] for f in fits[t].values()
                            if f["n"] > 0 and f["tau_high"] is not None])
                for t in TIER_ORDER}
    # D48-E1: the species tier median is taken over units that observed both a
    # within-species spread and another species; degenerate fits (t_lo == 0, no
    # negatives) must not pull it down.
    fallback[TIER_SPECIES] = _median([f["t_lo"] for f in fits[TIER_SPECIES].values()
                                      if f["n_pos"] > 0 and f["n_neg"] > 0
                                      and f["t_lo"] is not None and f["t_lo"] > 0.0])

    def _species_radius(genus: str) -> Tuple[Optional[float], bool, bool]:
        """(radius, inherited, capped) for one genus under D48-E1."""
        f = fits[TIER_SPECIES][genus]
        inherited = f["n_pos"] == 0 or not f["t_lo"]
        r = fallback[TIER_SPECIES] if inherited else f["t_lo"]
        capped = r is not None and r > ABSOLUTE_GENUS_MAX
        return (ABSOLUTE_GENUS_MAX if capped else r), inherited, capped

    def _high(tier: str, unit: str) -> Optional[float]:
        f = fits[tier].get(unit)
        if f is None or f["n"] == 0 or f["tau_high"] is None:
            return fallback[tier]
        return f["tau_high"]

    out_genus: Dict[str, dict] = {}
    raised: Dict[Tuple[str, str], float] = {}
    for genus in sorted(by_genus):
        sp_high, sp_inherited, sp_capped = _species_radius(genus)
        ge_high = _high(TIER_GENUS, genus)
        sp_fit = fits[TIER_SPECIES][genus]
        sp_low = sp_fit["tau_low"] if sp_fit["tau_low"] is not None else 0.0
        low_clamped = sp_high is not None and sp_low > sp_high   # D59-1
        if low_clamped:
            sp_low = sp_high
        # §2-c.a: only the upper tier moves.
        if ge_high is not None and sp_high is not None and ge_high < sp_high:
            raised[(TIER_GENUS, genus)] = ge_high
            ge_high = sp_high
        capped = min(ge_high, ABSOLUTE_GENUS_MAX) if ge_high is not None else None
        out_genus[genus] = {
            "tau_species_low": sp_low, "tau_species_high": sp_high,
            "tau_genus_raw": ge_high, "tau_genus": capped,
            "genus_radius_capped": bool(ge_high is not None and capped is not None
                                        and ge_high > capped),
            "species_radius_inherited": sp_inherited, "species_radius_capped": sp_capped,
            "species_low_clamped": low_clamped,
            "n": sp_fit["n"], "ci_low": sp_fit["ci_low"], "ci_high": sp_fit["ci_high"],
            "raised_from": raised.get((TIER_GENUS, genus))}

    out_complex: Dict[str, dict] = {}
    for cx in sorted(by_complex):
        parent = complex_parent[cx]
        cx_high = _high(TIER_COMPLEX, cx)
        sp_high = out_genus[parent]["tau_species_high"]
        if cx_high is not None and sp_high is not None and cx_high < sp_high:
            raised[(TIER_COMPLEX, cx)] = cx_high
            cx_high = sp_high
        # The genus tier must stay at or above the complex it contains.
        if out_genus[parent]["tau_genus_raw"] is not None and \
                out_genus[parent]["tau_genus_raw"] < cx_high:
            raised.setdefault((TIER_GENUS, parent), out_genus[parent]["tau_genus_raw"])
            out_genus[parent]["tau_genus_raw"] = cx_high
            out_genus[parent]["tau_genus"] = min(cx_high, ABSOLUTE_GENUS_MAX)
            out_genus[parent]["genus_radius_capped"] = cx_high > ABSOLUTE_GENUS_MAX
            out_genus[parent]["raised_from"] = raised[(TIER_GENUS, parent)]
        out_complex[cx] = {"tau_complex": cx_high, "parent": parent,
                           "n": fits[TIER_COMPLEX][cx]["n"],
                           "raised_from": raised.get((TIER_COMPLEX, cx))}

    return {"genus": out_genus, "complex": out_complex, "tier_median": fallback,
            "fits": fits, "lambda": lam}


# ── §3 resolvability by radius ─────────────────────────────────────────────
def resolvability(evidence: List[dict], meta: Dict[str, dict],
                  thresholds: dict, pair_min: Optional[Dict[Tuple[str, str], float]] = None
                  ) -> Dict[str, dict]:
    """Spec §3 as amended: the state is decided by *radius*, not by nearest neighbour.

    `evaluate` accepts every reference inside the calibrated radius (all close matches),
    so the resolvability table must predict that behaviour. `gap` is kept as a reported
    column; `bcm` needs a leave-one-out pass and is therefore None here — it is filled in
    by the S2 LOO run, and it does not enter the state.

    States: `undetermined` (no congener in the DB at all), `resolvable`,
    `unresolvable_in_complex`, `unresolvable_uncurated`.
    """
    by_species: Dict[str, List[dict]] = {}
    complex_of: Dict[str, str] = {}
    genus_of: Dict[str, str] = {}
    for r in evidence:
        by_species.setdefault(r["species"], []).append(r)
        complex_of.setdefault(r["species"], r["complex"])
        genus_of.setdefault(r["species"], r["genus"])

    if pair_min is None:
        raise ValueError(
            "resolvability() needs the species-pair minima: pass `pair_min`, or load it "
            "with load_species_pair_minima(ref_fasta). The per-record evidence cannot "
            "reconstruct it -- d_cx/d_het are minima over partners and drop the partner "
            "identity, so a radius rule built on them would be wrong.")
    congeners: Dict[str, List[Tuple[str, float]]] = {}
    for (a, b), d in pair_min.items():
        congeners.setdefault(a, []).append((b, d))
        congeners.setdefault(b, []).append((a, d))

    out: Dict[str, dict] = {}
    for sp in sorted(by_species):
        rows = by_species[sp]
        genus = genus_of[sp]
        radius = (thresholds["genus"].get(genus) or {}).get("tau_species_high")
        if radius is None:
            radius = thresholds["tier_median"][TIER_SPECIES]
        neighbours = sorted(congeners.get(sp, []), key=lambda t: (t[1], t[0]))
        inside = [(o, d) for o, d in neighbours if radius is not None and d <= radius]
        d_con_max = max((r["d_con"] for r in rows if r["d_con"] is not None), default=None)
        neg_min = _min_or_none(_min_or_none((r["d_cx"], r["d_het"])) for r in rows)
        gap = (neg_min - d_con_max) if (d_con_max is not None and neg_min is not None
                                        and len(rows) > 1) else None
        cx = complex_of[sp]
        if not neighbours:
            state = "undetermined"
        elif not inside:
            state = "resolvable"
        elif cx and all(complex_of.get(o, "") == cx for o, _ in inside):
            state = "unresolvable_in_complex"
        else:
            state = "unresolvable_uncurated"
        out[sp] = {"state": state, "gap": gap, "bcm": None,
                   "nearest_confusable": inside[0][0] if inside else
                                        (neighbours[0][0] if neighbours else None),
                   "nearest_confusable_k2p": inside[0][1] if inside else
                                            (neighbours[0][1] if neighbours else None),
                   "n_records": len(rows), "n_congeners": len(neighbours),
                   "n_within_radius": len(inside),
                   "single_reference": len(rows) == 1}
    return out
