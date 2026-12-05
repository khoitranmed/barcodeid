"""K-mer inverted index: build, query, and (BL-5b) load/save.

The KmerIndex class and rc/only_acgt are a pure move from barcodeid_engine.py.
load_index/save_index are new in BL-5b: the index artifact moves from a
gzipped pickle to a flat .barcodeid.npz, for two reasons recorded here
permanently: (1) unpickling resolves classes by module path, so the BL-5a
package refactor would break every existing index the moment KmerIndex left
the monolith; (2) pickle.load on an untrusted file executes arbitrary code —
an index someone downloads should never carry that risk. Legacy pickles
still load through a restricted Unpickler (KmerIndex only), with a
deprecation warning naming the rebuild command.
"""

import gzip
import json
import math
import pickle
import warnings
from collections import Counter, defaultdict
from typing import Any, Dict, List, Tuple

import numpy as np

from barcodeid.config import DEFAULT_STOPWORD_DF_FRAC

# ═══════════════════════════════════════════════════════════════════════
# [C] K-MER INDEX — from v1, kept 100%
# ═══════════════════════════════════════════════════════════════════════

_RC = str.maketrans({'A':'T','C':'G','G':'C','T':'A','U':'A',
                     'N':'N','R':'N','Y':'N','S':'N','W':'N','K':'N','M':'N',
                     'B':'N','D':'N','H':'N','V':'N','-':'-'})
_VALID = set("ACGT")

def rc(s: str) -> str:
    return s.upper().translate(_RC)[::-1]

def only_acgt(s: str) -> str: 
    return ''.join('T' if ch=='U' else (ch if ch in _VALID else 'N') for ch in s.upper())

class KmerIndex:
    def __init__(self, k=9, canonical=True, stride=1,
                 stopword_df_frac=DEFAULT_STOPWORD_DF_FRAC):
        self.k=k; self.canonical=canonical; self.stride=max(1,stride); self.stop=stopword_df_frac
        self.postings=defaultdict(list); self.df={}; self.N=0; self._idf={}
        
    def _canon(self, kmer:str)->str:
        if not self.canonical: return kmer
        r=rc(kmer); return kmer if kmer<=r else r
        
    def build(self, records: List[Tuple[str,str]]):
        dfc=Counter(); cache=[]
        for sid, seq in records:
            s=only_acgt(seq); self.N+=1; seen=set()
            for i in range(0,len(s)-self.k+1,self.stride):
                kmer=s[i:i+self.k]
                if 'N' in kmer: continue
                seen.add(self._canon(kmer))
            for k in seen: dfc[k]+=1
            cache.append((sid,s))
            
        max_df = max(3, int(self.stop * self.N))
        for sid,s in cache:
            emitted=set()
            for i in range(0,len(s)-self.k+1,self.stride):
                kmer=s[i:i+self.k]
                if 'N' in kmer: continue
                kmer=self._canon(kmer)
                if dfc[kmer]>max_df: continue
                if kmer not in emitted:
                    self.postings[kmer].append(sid); emitted.add(kmer)
        self.df=dict(dfc)
        self._idf={k: math.log((self.N+1)/(dfc[k]+1)) for k in dfc}
        
    def query(self, seq: str, top_k=100) -> List[Tuple[str,float]]:
        s=only_acgt(seq); scores=Counter(); q=set()
        for i in range(0,len(s)-self.k+1,self.stride):
            kmer=s[i:i+self.k]
            if 'N' in kmer: continue
            if self.canonical:
                r=rc(kmer); kmer = kmer if kmer<=r else r
            if kmer in q: continue
            q.add(kmer); w=self._idf.get(kmer,0.0)
            for sid in self.postings.get(kmer,[]): scores[sid]+=w
        if not scores: return []
        # Scores are normalised by the number of distinct query k-mers (qn). This
        # keeps RANKING stable but makes the absolute score depend on query
        # length (L3): a `min_retr_score` cutoff is therefore not comparable
        # across queries of different lengths — use it only as a coarse filter.
        qn=max(1,len(q))
        ranked=[(sid, sc/qn) for sid,sc in scores.items()]
        ranked.sort(key=lambda x:x[1], reverse=True)
        return ranked[:top_k]

def _read_index_params(index_path: str) -> Dict[str, Any]:
    """Read the retrieval parameters (k, stride, stopword fraction) back from
    an index artifact — v2 header when present, legacy pickle otherwise. Used
    so leave-one-out calibration retrieves with the SAME settings as the
    deployed index instead of hard-coded defaults."""
    with open(index_path, "rb") as f:
        magic = f.read(2)
    if magic == b"PK":  # v2 npz: read the header only
        with np.load(index_path, allow_pickle=False) as z:
            meta = json.loads(bytes(z["meta_json"]).decode("utf-8"))
        return {
            "k": int(meta.get("k", 9)),
            "stride": int(meta.get("stride", 1)),
            "stop": float(meta.get("stopword_df_frac", DEFAULT_STOPWORD_DF_FRAC)),
        }
    with gzip.open(index_path, "rb") as f:
        ki = _LegacyIndexUnpickler(f).load()["ki"]
    return {
        "k": int(getattr(ki, "k", 9)),
        "stride": int(getattr(ki, "stride", 1)),
        "stop": float(getattr(ki, "stop", DEFAULT_STOPWORD_DF_FRAC)),
    }


# ── BL-5b: index artifact format v2 ────────────────────────────────────

INDEX_FORMAT_VERSION = 1
GZIP_MAGIC = bytes([31, 139])  # gzip magic 0x1f 0x8b, spelled numerically
INDEX_V2_SUFFIX = ".barcodeid.npz"


class _LegacyIndexUnpickler(pickle.Unpickler):
    """Load a legacy pickled index while refusing to resolve anything except
    the KmerIndex class itself (from any of the module paths it was ever
    pickled under). Every other global is rejected: pickle.load on an
    untrusted file is arbitrary code execution, and an index file needs
    exactly one class to rehydrate."""
    _ALLOWED_MODULES = {"__main__", "barcodeid_engine", "barcodeid.kmer_index"}
    # A legitimate index pickle needs exactly these non-KmerIndex globals:
    # postings is a collections.defaultdict whose default_factory is list.
    _ALLOWED_GLOBALS = {("collections", "defaultdict"), ("builtins", "list")}

    def find_class(self, module, name):
        if name == "KmerIndex" and module in self._ALLOWED_MODULES:
            return KmerIndex
        if (module, name) in self._ALLOWED_GLOBALS:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(
            f"legacy index pickle references disallowed global {module}.{name}")


def save_index(path: str, ki: "KmerIndex", ref_db: Dict[str, str]) -> None:
    """Write the v2 flat index artifact (.barcodeid.npz).

    Postings are flattened CSR-style IN their current list order: query()
    accumulates float idf weights in postings order, and ties in the ranked
    output are broken by accumulation/insertion order, so preserving it is
    required for bit-identical retrieval after a round-trip.
    """
    ref_ids = list(ref_db.keys())
    ref_pos = {sid: i for i, sid in enumerate(ref_ids)}
    kmers = sorted(ki.df.keys())
    df_counts = np.array([ki.df[k] for k in kmers], dtype=np.int32)
    offsets = np.zeros(len(kmers) + 1, dtype=np.int64)
    refidx: List[int] = []
    for i, k in enumerate(kmers):
        sids = ki.postings.get(k, [])
        refidx.extend(ref_pos[s] for s in sids)
        offsets[i + 1] = len(refidx)
    meta = {
        "format_version": INDEX_FORMAT_VERSION,
        "engine_version": __import__("barcodeid").VERSION,
        "k": int(ki.k), "stride": int(ki.stride),
        "stopword_df_frac": float(ki.stop), "canonical": bool(ki.canonical),
        "N": int(ki.N), "n_kmers": len(kmers), "n_refs": len(ref_ids),
    }
    np.savez_compressed(
        path,
        meta_json=np.frombuffer(json.dumps(meta).encode("utf-8"), dtype=np.uint8),
        kmers=np.array(kmers, dtype=f"S{ki.k}"),
        df_counts=df_counts,
        post_offsets=offsets,
        post_refidx=np.array(refidx, dtype=np.int32),
        # D23-E9: fixed-width unicode, never dtype=object -- an object array is a
        # pickle inside the npz, and load_index reads with allow_pickle=False.
        ref_ids=np.array(ref_ids, dtype=str),
        ref_seqs=np.array([ref_db[s] for s in ref_ids], dtype=str),
    )


def load_index(path: str) -> Tuple["KmerIndex", Dict[str, str]]:
    """Load an index artifact: v2 .barcodeid.npz, or a legacy gzipped pickle.

    Dispatch is by magic bytes, never by extension. Anything unrecognized or
    corrupt fails closed with a named error — no partial loads.
    """
    with open(path, "rb") as f:
        magic = f.read(2)

    if magic == GZIP_MAGIC:  # legacy gzipped pickle
        warnings.warn(
            f"{path}: legacy pickle index (deprecated); rebuild with "
            f"'python barcodeid_engine.py build-index <ref.fasta>'",
            DeprecationWarning, stacklevel=2)
        try:
            with gzip.open(path, "rb") as f:
                obj = _LegacyIndexUnpickler(f).load()
            return obj["ki"], obj["ref_db"]
        except Exception as e:
            raise SystemExit(f"[ERROR] Unrecognized or corrupt index: {path} ({e})")

    if magic == b"PK":  # zip container -> npz
        try:
            with np.load(path, allow_pickle=False) as z:
                meta = json.loads(bytes(z["meta_json"]).decode("utf-8"))
                fv = meta.get("format_version")
                if fv != INDEX_FORMAT_VERSION:
                    raise SystemExit(
                        f"[ERROR] Index {path} has format_version {fv}; this "
                        f"engine reads version {INDEX_FORMAT_VERSION}. "
                        f"Upgrade the engine or rebuild the index.")
                kmers = [k.decode("ascii") for k in z["kmers"]]
                df_counts = z["df_counts"]
                offsets = z["post_offsets"]
                refidx = z["post_refidx"]
                ref_ids = [str(s) for s in z["ref_ids"]]
                ref_seqs = [str(s) for s in z["ref_seqs"]]
        except SystemExit:
            raise
        except ValueError as e:
            if "allow_pickle" in str(e):   # D23-E9: object arrays are never unpickled
                raise SystemExit(
                    f"[ERROR] Index {path} stores object (pickled) arrays, which this "
                    f"engine refuses to load; rebuild it with 'python barcodeid_engine.py "
                    f"build-index <ref.fasta>'.")
            raise SystemExit(f"[ERROR] Unrecognized or corrupt index: {path} ({e})")
        except Exception as e:
            raise SystemExit(f"[ERROR] Unrecognized or corrupt index: {path} ({e})")

        ki = KmerIndex.__new__(KmerIndex)
        ki.k = int(meta["k"]); ki.canonical = bool(meta["canonical"])
        ki.stride = int(meta["stride"]); ki.stop = float(meta["stopword_df_frac"])
        ki.N = int(meta["N"])
        ki.df = {k: int(c) for k, c in zip(kmers, df_counts)}
        # _idf is a pure function of df and N -- recomputed identically.
        ki._idf = {k: math.log((ki.N + 1) / (c + 1)) for k, c in ki.df.items()}
        ki.postings = defaultdict(list)
        for i, k in enumerate(kmers):
            lo, hi = int(offsets[i]), int(offsets[i + 1])
            if hi > lo:
                ki.postings[k] = [ref_ids[j] for j in refidx[lo:hi]]
        ref_db = dict(zip(ref_ids, ref_seqs))
        return ki, ref_db

    raise SystemExit(f"[ERROR] Unrecognized or corrupt index: {path} "
                     f"(unknown magic {magic!r})")
