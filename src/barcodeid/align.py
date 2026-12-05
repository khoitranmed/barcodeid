"""Alignment (Gotoh affine semiglobal), orientation probe, K2P distance.

Pure move from barcodeid_engine.py (BL-5a): no logic changes.
"""

import math
from typing import Optional

import numpy as np

from barcodeid.config import (COVERAGE_MIN_FRAC, K2P_SATURATION_CEILING,
                            ORIENTATION_PROBE_MIN_MARGIN)
from barcodeid.kmer_index import _VALID, only_acgt, rc

# ═══════════════════════════════════════════════════════════════════════
# [D] ALIGNMENT + K2P — from v1, kept 100%
# ═══════════════════════════════════════════════════════════════════════

def align_semiglobal_banded(a: str, b: str, match=2, mismatch=-1,
                            gap_open=-12, gap_extend=-8, band=64, gap=None):
    """Banded affine-gap overlap alignment (Gotoh) with free terminal gaps.

    Affine gaps (a large gap-open + small gap-extend) are the bioinformatics
    standard (MAFFT/EMBOSS/BLAST). A too-cheap linear gap (the old gap=-2, only
    2x the mismatch) let the aligner scatter many tiny gaps through divergent
    regions; because K2P uses pairwise deletion, those substitutions were then
    discarded, collapsing genuinely distinct ITS species (e.g. C. metapsilosis
    vs C. orthopsilosis) to ~0. With gap_open >> mismatch the aligner prefers
    substitutions, so K2P sees the real divergence; gap_extend ~ mismatch keeps
    real long indels affordable. Terminal gaps are free (overlap alignment) so
    SSU/LSU flanks on full-length query records are not penalised.
    """
    if gap is not None:           # backward-compat: linear gap -> open==extend
        gap_open = gap_extend = gap
    a = only_acgt(a); b = only_acgt(b)
    na, nb = len(a), len(b)
    if na == 0 or nb == 0:
        return (0, a, b)
    # `band` is accepted for backward compatibility but no longer used: this is a
    # full-matrix overlap DP, so the end cell is always reachable regardless of
    # the query/reference length difference (subsumes the old adaptive-band fix).
    # int32 halves DP memory vs int64. Safe: |score| <= match*max_len ≈ 3600
    # (QUERY_MAX_SEQUENCE_LENGTH=1800), and NEG = -(2**30) leaves > 10**9 of
    # headroom before int32 underflow even after repeated gap penalties.
    NEG = -(2 ** 30)
    bb = np.frombuffer(b.encode("ascii"), dtype=np.uint8).astype(np.int32)  # len nb
    idx = np.arange(nb + 1, dtype=np.int32)
    # Score states (integer-valued) and traceback pointers, row-vectorised.
    M = np.full((na + 1, nb + 1), NEG, dtype=np.int32)
    Ix = np.full((na + 1, nb + 1), NEG, dtype=np.int32)
    Iy = np.full((na + 1, nb + 1), NEG, dtype=np.int32)
    pM = np.zeros((na + 1, nb + 1), dtype=np.int8)   # 0=M 1=Ix 2=Iy (diag source)
    pIx = np.zeros((na + 1, nb + 1), dtype=np.int8)  # 1=extend else open
    pIy = np.zeros((na + 1, nb + 1), dtype=np.int8)  # 1=extend else open
    # Free leading terminal gaps: border M cells cost 0.
    M[0, :] = 0
    M[:, 0] = 0

    for i in range(1, na + 1):
        ai = ord(a[i - 1])
        score = np.where(bb == ai, match, mismatch)          # len nb (j=1..nb)
        pm, pix, piy = M[i - 1], Ix[i - 1], Iy[i - 1]
        prev_best = np.maximum(np.maximum(pm, pix), piy)
        src = np.where(prev_best == pm, 0, np.where(prev_best == pix, 1, 2)).astype(np.int8)
        M[i, 1:] = prev_best[:-1] + score
        pM[i, 1:] = src[:-1]
        # Ix: gap in b (vertical), from row i-1
        ix_open = pm + gap_open
        ix_ext = pix + gap_extend
        Ix[i] = np.maximum(ix_open, ix_ext)
        pIx[i] = (ix_ext >= ix_open).astype(np.int8)
        Ix[i, 0] = NEG
        # Iy: gap in a (horizontal). Iy[j] = open + extend*(j-1) + max_{m<j}(M[i,m]-extend*m)
        h = M[i] - gap_extend * idx
        pref = np.maximum.accumulate(h)
        Iy[i, 1:] = gap_open + gap_extend * (idx[1:] - 1) + pref[:-1]
        ext_from = np.zeros(nb + 1, dtype=np.int8)
        ext_from[1:] = (Iy[i, 1:] == Iy[i, :-1] + gap_extend).astype(np.int8)
        pIy[i] = ext_from

    # Free trailing terminal gaps: best over last row OR last column, any state.
    best = NEG; end = (0, na, nb)
    for state, store in ((0, M), (1, Ix), (2, Iy)):
        row = store[na]
        jb = int(np.argmax(row)); vb = int(row[jb])
        if vb > best: best = vb; end = (state, na, jb)
        col = store[:, nb]
        ib = int(np.argmax(col)); vc = int(col[ib])
        if vc > best: best = vc; end = (state, ib, nb)

    state, i, j = end
    xa = []; yb = []
    while True:
        if state == 0:        # M
            if i == 0 or j == 0:
                break
            xa.append(a[i - 1]); yb.append(b[j - 1])
            state = int(pM[i, j]); i -= 1; j -= 1
        elif state == 1:      # Ix (gap in b, consume a)
            xa.append(a[i - 1]); yb.append('-')
            state = 1 if pIx[i, j] else 0; i -= 1
        else:                 # Iy (gap in a, consume b)
            xa.append('-'); yb.append(b[j - 1])
            state = 2 if pIy[i, j] else 0; j -= 1
    return best, ''.join(reversed(xa)), ''.join(reversed(yb))


def _aligner():
    """Resolve the aligner through the barcodeid_engine shim when it carries an
    override. The historical patch point is the monolith module attribute
    (tests and downstream code monkeypatch barcodeid_engine.align_semiglobal_banded
    to count or stub alignments); after the BL-5a split the internal calls
    below would silently bypass such a patch, so honor it here. With no
    override installed this returns the local function — one dict lookup of
    overhead against a DP that costs milliseconds."""
    import sys
    shim = sys.modules.get("barcodeid_engine")
    if shim is not None:
        fn = getattr(shim, "align_semiglobal_banded", None)
        if fn is not None and fn is not align_semiglobal_banded:
            return fn
    return align_semiglobal_banded


def _orient_margin() -> float:
    """Same shim-override contract as _aligner(), for the probe margin:
    the historical knob is barcodeid_engine.ORIENTATION_PROBE_MIN_MARGIN (tests
    rebind it to force the no-probe path)."""
    import sys
    shim = sys.modules.get("barcodeid_engine")
    if shim is not None:
        val = getattr(shim, "ORIENTATION_PROBE_MIN_MARGIN", None)
        if val is not None:
            return float(val)
    return ORIENTATION_PROBE_MIN_MARGIN


def probe_orientation(qseq: str, ref_seq: str, **kw) -> Optional[bool]:
    """Decide once whether `qseq` reads on the reverse strand of the reference set.

    Returns True (query is reverse-complemented), False (forward), or None when
    the probe is not decisive enough to trust — callers must then fall back to
    per-pair orientation testing.

    Strand cannot be read off the k-mer index: it is built with canonical=True,
    so query(q) and query(rc(q)) return identical scores by construction. It has
    to come from an alignment.
    """
    _align = _aligner()
    s_fwd, _x, _y = _align(qseq, ref_seq, **kw)
    s_rev, _x2, _y2 = _align(qseq, rc(ref_seq), **kw)
    win, lose = max(s_fwd, s_rev), min(s_fwd, s_rev)
    if win <= 0:
        return None
    if (win - lose) / abs(win) < _orient_margin():
        return None
    return s_rev > s_fwd


def best_oriented_alignment(a: str, b: str, orientation: Optional[bool] = None, **kw):
    """Align `a` to `b`, trying both strands unless `orientation` is already known.

    `orientation=None` (default) preserves the original behaviour: align both
    strands and keep the better. Pass True/False — from `probe_orientation` — to
    align only that strand and halve the work. Sequencing reads arrive in one
    orientation, so a verdict established once for a query is valid for every
    reference it is then compared against.
    """
    _align = _aligner()
    if orientation is not None:
        b_dir = rc(b) if orientation else b
        s, x, y = _align(a, b_dir, **kw)
        return (s, x, y, bool(orientation))
    s1,x1,y1 = _align(a,b,**kw)
    b_rc = rc(b)
    s2,x2,y2 = _align(a,b_rc,**kw)
    return (s2,x2,y2,True) if s2>s1 else (s1,x1,y1,False)

def k2p_from_pairwise(xa: str, yb: str) -> float:
    pur={'A','G'}; tr=0; tv=0; valid=0
    for ba,bb in zip(xa,yb):
        if ba=='-' or bb=='-': continue
        if ba not in _VALID or bb not in _VALID: continue
        valid+=1
        if ba!=bb:
            if (ba in pur and bb in pur) or (ba not in pur and bb not in pur): tr+=1
            else: tv+=1
    if valid==0: return float('nan')
    p=tr/valid; q=tv/valid
    a1=1-2*p-q; a2=1-2*q
    if a1<=1e-10 or a2<=1e-10: return K2P_SATURATION_CEILING
    result = -0.5*math.log(a1) - 0.25*math.log(a2)
    return min(K2P_SATURATION_CEILING, max(0.0, result))


#: Identity of the K2P definition used by every engine caller (k2p_with_coverage).
#: Written into the ref_nn_* cache header, so evidence computed under another
#: definition is a cache miss rather than silently reused (D48-E3).
K2P_SEMANTICS = f"gotoh-affine;k2p;coverage_min_frac={COVERAGE_MIN_FRAC}"


def _n_acgt(seq: str) -> int:
    return sum(1 for ch in only_acgt(seq) if ch in _VALID)


def k2p_with_coverage(a: str, b: str, xa: str, yb: str) -> float:
    """K2P of the alignment (xa, yb) of the input sequences `a` and `b`, or nan
    when the alignment covers too little of the shorter sequence (D48-E3).

    coverage = valid_sites / min(n_acgt(a), n_acgt(b)), valid_sites being the
    columns k2p_from_pairwise counts (both bases ACGT). n_acgt is counted on the
    INPUT sequences: the overlap aligner's traceback stops at the first row or
    column, so terminal overhangs are not in xa/yb at all. A query fully
    contained in a longer reference keeps coverage 1.0 (partial-region queries
    are unaffected); two sequences that only dovetail are refused.

    Every engine and app K2P caller goes through this function;
    k2p_from_pairwise stays the raw kernel."""
    n = min(_n_acgt(a), _n_acgt(b))
    valid = sum(1 for x, y in zip(xa, yb) if x in _VALID and y in _VALID)
    if n == 0 or valid / n < COVERAGE_MIN_FRAC:
        return float('nan')
    return k2p_from_pairwise(xa, yb)
