"""Environment parsing helpers and module-level constants.

Leaf module of the package: imports nothing from barcodeid, so every other
module can depend on it without risking an import cycle. Env-driven values
are evaluated at import time — a garbage override (e.g. BARCODEID_K2P_MAX=abc)
fails the import of the whole engine, fast and named (F9).
"""

import math
import os


def _env_float(name: str, default: str) -> float:
    """Read a float env override; fail fast (naming the variable) on garbage
    instead of dying later with an anonymous ValueError mid-run."""
    raw = os.getenv(name, default)
    try:
        return float(raw)
    except ValueError:
        raise SystemExit(f"[CONFIG ERROR] env {name}={raw!r} is not a valid number")


def _env_int(name: str, default: str) -> int:
    raw = os.getenv(name, default)
    try:
        return int(raw)
    except ValueError:
        raise SystemExit(f"[CONFIG ERROR] env {name}={raw!r} is not a valid integer")


# Absolute safety ceiling for genus-level acceptance: a hard backstop, not the
# primary gate (design invariant 9). D48-E14: a constant, never read from the
# environment -- ITS_TAU_OUT_CAP acts only on the rc6 quantile tau_out
# (evaluate._sanitize_tau_out). (Previously a hard 0.10, which made the
# calibrated (0.10, 0.12] zone unreachable; then max(0.12, ITS_TAU_OUT_CAP),
# which let an env knob move a safety invariant.)
ABSOLUTE_GENUS_MAX = 0.12

# D48-B2: ITS_TAU_OUT_CAP (rc6 quantile tau_out, evaluate._sanitize_tau_out and
# cli calibrate) must be finite and 0 < cap <= ABSOLUTE_GENUS_MAX. A larger cap
# would raise tau_out into (0.12, cap], a zone _evaluate_genus_level never accepts.
_TAU_OUT_CAP = _env_float("ITS_TAU_OUT_CAP", "0.12")
if not (math.isfinite(_TAU_OUT_CAP) and 0.0 < _TAU_OUT_CAP <= ABSOLUTE_GENUS_MAX):
    raise SystemExit(f"[CONFIG ERROR] env ITS_TAU_OUT_CAP={_TAU_OUT_CAP!r} must be a finite "
                     f"number with 0 < cap <= ABSOLUTE_GENUS_MAX ({ABSOLUTE_GENUS_MAX})")
_IUPAC = set("ACGTUWSMKRYBDHVN-")

# Finite ceiling for the K2P distance. The K2P transform diverges to +inf when
# the transition/transversion proportions saturate (a1=1-2p-q<=0 or a2=1-2q<=0),
# which happens for very divergent pairs — common for fast-evolving protein-coding
# loci. Returning inf made run_query/calibration silently DROP the pair, so a
# genuinely out-of-distribution query could end up with no finite distance and an
# error instead of an honest "unknown/very distant". Clamp to a large finite value
# so the OOD signal survives ranking and calibration. Override via BARCODEID_K2P_MAX.
# D48-E14: the ceiling must be finite and > 0 -- nan/inf would reintroduce the
# silent drop described above, and 0 would make every pair "identical".
K2P_SATURATION_CEILING = _env_float("BARCODEID_K2P_MAX", "2.0")
if not (math.isfinite(K2P_SATURATION_CEILING) and K2P_SATURATION_CEILING > 0.0):
    raise SystemExit(f"[CONFIG ERROR] env BARCODEID_K2P_MAX={K2P_SATURATION_CEILING!r} must be "
                     f"a finite number > 0")

# D48-E3: minimum share of the shorter sequence that an alignment must cover
# for its K2P to count: valid_sites / min(n_acgt(a), n_acgt(b)). Below it the
# pair is refused (nan), like any other non-finite K2P. A dovetail overlap of a
# few dozen bases otherwise gives K2P 0.0 on a handful of sites. Value fixed from
# the P-S2 step-1 C1 measurement on run6 (ref-ref pairs only).
COVERAGE_MIN_FRAC = 0.8

# QC constants (from v3)
MIN_SEQUENCE_LENGTH = 100
MAX_SEQUENCE_LENGTH = 1500
MAX_N_PERCENT = 0.10
MIN_GC_PERCENT = 0.20
MAX_GC_PERCENT = 0.80
LOW_COMPLEXITY_THRESHOLD = 0.70
QUERY_MIN_SEQUENCE_LENGTH = 80
QUERY_MAX_SEQUENCE_LENGTH = 1800
QUERY_MAX_N_PERCENT = 0.15

# A probe is trusted to fix the strand for a whole query only if the winning
# orientation beats the loser by this relative margin: (win-lose)/|win|.
#
# Measured on the shipped set, the two populations are far apart: a real query
# against its nearest reference scores 0.95-0.97 (the correct strand wins by
# ~20x), while a random out-of-distribution sequence sits at 0.22 (both strands
# are noise, so the winner is arbitrary). 0.5 falls in the empty space between
# them, so the gate is decisive on real data and refuses on noise.
ORIENTATION_PROBE_MIN_MARGIN = _env_float("ITS_ORIENT_MIN_MARGIN", "0.5")

# A curve needs at least this many examples of EACH outcome before it is trusted.
# genus:Candida was fitted on 73 correct and 4 incorrect: two distinct y values,
# so it passed a naive "is it constant?" test, yet 4 points cannot locate a
# decision boundary and all four sat beyond d=0.8, leaving P=1.0 across the whole
# clinically relevant range.
CALIB_MIN_CLASS_SUPPORT = _env_int("ITS_CALIB_MIN_CLASS", "5")

# B2.3 (roadmap 5.1.3): single source for the `identify` top_k/band defaults.
# Before this, cli.py's `identify` subparser hardcoded --top-k/--band as
# literal 50/64 (ignoring ITS_TOPK/ITS_BAND entirely unless the flag was
# passed explicitly), while `cmd_simple_mode` read the same two env vars
# with the same fallback numbers for the exact same parameters -- one
# constant duplicated as two independently-maintained literals. Both call
# sites now read these, so ITS_TOPK/ITS_BAND affect `identify` the same way
# they already did simple mode; the fallback values (50/64) are unchanged.
DEFAULT_IDENTIFY_TOP_K = _env_int("ITS_TOPK", "50")
DEFAULT_IDENTIFY_BAND = _env_int("ITS_BAND", "64")

# Fraction of references a k-mer may appear in before `KmerIndex.build` drops it.
# 1.0 = keep everything, which is the only safe default here.
#
# This was 0.02 (a cap of 5 references in 288) and it silently broke retrieval.
# Fungal ITS is conserved enough that a 9-mer routinely occurs in dozens of
# references — the median 9-mer of a real Fusarium query sat in 34 of 288. In a
# densely-sampled clade EVERY k-mer of a sequence cleared the cap, so the
# sequence vanished from the index: two shipped TYPE strains could not retrieve
# themselves, and survivors retrieved a truncated candidate set that hid their
# true near-neighbours, producing confident species calls measured against an
# unrelated genus. The failure scaled the wrong way — the better sampled a
# species was, the less findable it became.
#
# The cap was never load-bearing: idf = log((N+1)/(df+1)) already drives a
# ubiquitous k-mer's weight to 0 continuously, without a cliff. It bought 0.06%
# of call time (0.33 ms of a 546 ms identification). Lower it only if retrieval
# is ever shown to be the bottleneck, and re-check `tests/test_retrieval_recall.py`.
DEFAULT_STOPWORD_DF_FRAC = 1.0

# ── Decision rule (rc9, T1) ──────────────────────────────────────────────
# `ITS_DECISION_RULE` selects the decision cascade `run_query` applies after the
# three level evaluators have run. Since v1.0-rc9 the hybrid rule is the
# default; the rc6 cascade stays reachable by name so the pre-rc9 behaviour
# (and its golden file, tests/golden_calls_rc6.json) can always be reproduced.
#
#   unset / ""   -> DECISION_RULE_HYBRID  (default since v1.0-rc9)
#   "hybrid"     -> DECISION_RULE_HYBRID
#   "rc6"        -> DECISION_RULE_RC6     (pre-rc9 cascade, quantile thresholds)
#   anything else -> SystemExit naming the variable, like every other env knob
#
# The rule also decides WHICH thresholds file `resolve_ref_files` returns next
# to a reference FASTA (io_fasta.THRESHOLDS_SUFFIX_BY_RULE): the hybrid rule
# reads `<base>_thresholds.json` (calibrate --method nn), the rc6 rule reads
# `<base>_thresholds_quantile.json` (calibrate --method quantile).
DECISION_RULE_HYBRID = "hybrid"
DECISION_RULE_RC6 = "rc6"
DECISION_RULES = (DECISION_RULE_HYBRID, DECISION_RULE_RC6)
DECISION_RULE_ENV = "ITS_DECISION_RULE"


def decision_rule() -> str:
    """The active decision rule, read from ITS_DECISION_RULE on every call.

    Read per call (not at import) so a test can switch rules with monkeypatch
    and so `identify` sees the environment it was launched with.
    """
    raw = os.getenv(DECISION_RULE_ENV, "")
    value = raw.strip().lower()
    if value == "":
        return DECISION_RULE_HYBRID
    if value in DECISION_RULES:
        return value
    raise SystemExit(
        f"[CONFIG ERROR] env {DECISION_RULE_ENV}={raw!r} is not a decision rule; "
        f"expected one of {', '.join(DECISION_RULES)} (unset = {DECISION_RULE_HYBRID})")
