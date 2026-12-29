"""
LEGACY HISTORICAL SCRIPT (v0.1.0 baseline, 2026-12-16).
Superseded by the reproducible end-to-end builder `build_v0_1_3.py`.
Upstream paths updated below to match the current `processed_data/exploration/` layout.
"""
import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os
import re
import ast
import json
import math
import time
import sqlite3
import warnings
import numpy as np
import pandas as pd
from scipy.interpolate import interp1d

warnings.filterwarnings("ignore")

# ==============================================================================
# PATHS
# ==============================================================================
V1_ROOT = str(_REPO_ROOT / "processed_data/lipid_cat_eppendorf_v1")
INPUTS_DIR = os.path.join(V1_ROOT, "inputs")
ANNOT_DIR = os.path.join(V1_ROOT, "annotations")
TABLES_DIR = os.path.join(V1_ROOT, "tables")
LIBS_DIR = os.path.join(V1_ROOT, "libraries")
SQLITE_PATH = os.path.join(V1_ROOT, "lipid_cat_eppendorf_v1.sqlite")

os.makedirs(TABLES_DIR, exist_ok=True)
os.makedirs(LIBS_DIR, exist_ok=True)

# Upstream audited 4-platform paths
AUDIT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/audit")
PAPER_RECALL_CSV = os.path.join(AUDIT_DIR, "paper_268_ubq_4platform_recall.csv")
NEW_POS_CSV = os.path.join(AUDIT_DIR, "newly_discovered_pos_ge3_platforms.csv")
NEW_NEG_CSV = os.path.join(AUDIT_DIR, "newly_discovered_neg_ge3_platforms.csv")

BR_MS1_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet")
BR_TGT40_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")
BR_DDAP_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_pos_e2027_library.parquet")
BR_DDAN_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_neg_e2027_library.parquet")

QE_B = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full")
QE_P_MS1_PQ = os.path.join(QE_B, "qehf_pos_aligned_ms1.parquet")
QE_N_MS1_PQ = os.path.join(QE_B, "qehf_neg_aligned_ms1.parquet")
QE_P20_PQ = os.path.join(QE_B, "qehf_pos_shcd20_library.parquet")
QE_P40_PQ = os.path.join(QE_B, "qehf_pos_shcd40_library.parquet")
QE_N20_PQ = os.path.join(QE_B, "qehf_neg_shcd20_library.parquet")
QE_N40_PQ = os.path.join(QE_B, "qehf_neg_shcd40_library.parquet")

AG_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent")
AG_P_MS1_PQ = os.path.join(AG_DIR, "step2_ms1", "agilent_pos_aligned_ms1.parquet")
AG_N_MS1_PQ = os.path.join(AG_DIR, "step2_ms1", "agilent_neg_aligned_ms1.parquet")
AG_RT_JSON = os.path.join(AG_DIR, "step2_ms1", "rt_mapping_agilent_vs_bruker.json")
AG_P40_PQ = os.path.join(AG_DIR, "step3_targeted_ms2", "agilent_pos_targeted_cid40_library.parquet")
AG_N40_PQ = os.path.join(AG_DIR, "step3_targeted_ms2", "agilent_neg_targeted_cid40_library.parquet")

EX_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris")
EX_P_MS1_PQ = os.path.join(EX_DIR, "step2_ms1", "exploris_pos_aligned_ms1.parquet")
EX_N_MS1_PQ = os.path.join(EX_DIR, "step2_ms1", "exploris_neg_aligned_ms1.parquet")
EX_P_MS2_PQ = os.path.join(EX_DIR, "step3_ms2", "exploris_pos_master_targeted_shcd_library.parquet")
EX_N_MS2_PQ = os.path.join(EX_DIR, "step3_ms2", "exploris_neg_e27_targeted_shcd_library.parquet")
EX_RT_CURVE_CSV = os.path.join(EX_DIR, "step4_cross_lc_compare", "cross_lc_rt_mapping_curve.csv")

# Peer deliverables (#16 inputs & #17 annotations)
BR2023_PQ = os.path.join(INPUTS_DIR, "bruker_2023_cleaned_ms2.parquet")
SPLASH_CSV = os.path.join(INPUTS_DIR, "splash_standards_all_adducts.csv")
SOLVENT_CSV = os.path.join(INPUTS_DIR, "paper_solvent_contaminants_S1_S3.csv")

STRUCT_CSV = os.path.join(ANNOT_DIR, "paper_structures_enriched.csv")
KELLER_CSV = os.path.join(ANNOT_DIR, "keller2008_putative_matches.csv")
ADDUCT_LINKS_CSV = os.path.join(ANNOT_DIR, "new_features_known_adduct_links.csv")

RINGING_GHOST_KEYS = {
    ("Pos", "P0017", 647.5962),
    ("Pos", "P0018", 680.6222),
    ("Pos", "P0019", 647.7034),
    ("Pos", "P0022", 663.5934),
    ("Pos", "P0028", 680.7293),
    ("Pos", "P0028", 663.6978),
    ("Pos", "P0040", 1343.1240),
    ("Pos", "P0045", 1343.2720),
    ("Pos", "P0081", 647.8163),
    ("Pos", "P0130", 764.7261),
    ("Neg", "P0164", 283.6304),
}


# ==============================================================================
# UTILITY & SANITIZATION HELPERS
# ==============================================================================
def clean_str(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return ""
    s = str(val).strip()
    if s.lower() in ("nan", "none", "null", "na", "n/a"):
        return ""
    return re.sub(r"\s+", " ", s)


def parse_peaks_raw(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return []
    if isinstance(val, (list, tuple, np.ndarray)):
        pts = val
    else:
        s = str(val).strip()
        if not s or s in ("[]", "No data", "nan", "None"):
            return []
        try:
            pts = json.loads(s)
        except Exception:
            try:
                pts = ast.literal_eval(s)
            except Exception:
                return []
    out = []
    for p in pts:
        if len(p) >= 2:
            m, i = float(p[0]), float(p[1])
            if np.isfinite(m) and np.isfinite(i) and m > 0 and i > 0:
                out.append((m, i))
    return out


def sanitize_spectrum(peaks_raw, prec_mz, instrument="", min_rel=0.5, max_offset=2.0, min_sep_da=0.0205):
    """
    Uniform zero-artifact sanitizer for ALL platforms:
    - Removes Exploris RF226 notch [226.75, 226.84] if present
    - Caps strictly at m <= prec_mz + 2.0 Da
    - Normalizes base peak = 100.0 and filters rel >= min_rel (0.5%)
    - Greedy intensity-descending <20.5 mDa suppression (0 <20 mDa splits, preserving stronger peak exact m/z)
    - Sorts ascending by m/z
    """
    pts = parse_peaks_raw(peaks_raw)
    if not pts:
        return []
    arr = np.array(pts, dtype=np.float64)
    mask = (arr[:, 0] <= prec_mz + max_offset) & (arr[:, 1] > 0)
    if "Exploris" in instrument:
        mask &= ~((arr[:, 0] >= 226.75) & (arr[:, 0] <= 226.84))
    arr = arr[mask]
    if len(arr) == 0:
        return []

    max_i = float(arr[:, 1].max())
    if max_i <= 0:
        return []
    arr[:, 1] = arr[:, 1] / max_i * 100.0
    arr = arr[arr[:, 1] >= min_rel]
    if len(arr) == 0:
        return []

    # Greedy intensity-descending <20.5 mDa suppression
    order = np.argsort(arr[:, 1])[::-1]
    kept = []
    for idx in order:
        m, inten = float(arr[idx, 0]), float(arr[idx, 1])
        if any(abs(m - km) < min_sep_da for km, _ in kept):
            continue
        kept.append((m, inten))

    kept.sort(key=lambda x: x[0])
    # Re-normalize base peak to exact 100.0
    bp = max(x[1] for x in kept)
    return [[round(m, 5), round(i / bp * 100.0, 3)] for m, i in kept]


def recompute_spectrum_metrics_and_tier(peaks, prec_mz, purity, snr, max_bp, orig_tier, inst, acq_mode=""):
    """
    Uniform mutually exclusive quality tiering across all platforms:
    C_LowSignal -> B2_LowFrag -> B1_Chimeric -> A_High
    """
    if not peaks:
        return "D_NoMS2", np.nan, np.nan, np.nan, 0, 0
    arr = np.array(peaks, dtype=np.float64)
    mzs, ints = arr[:, 0], arr[:, 1]
    tot = float(ints.sum())
    low_cut = float(mzs.min())
    prec_strict = float(ints[np.abs(mzs - prec_mz) <= 0.5].sum() / tot) if tot > 0 else 1.0
    prec_iso = float(ints[(mzs >= prec_mz - 0.5) & (mzs <= prec_mz + 2.5)].sum() / tot) if tot > 0 else 1.0
    non_prec_gt5 = int(np.sum(((mzs < prec_mz - 0.5) | (mzs > prec_mz + 2.5)) & (ints >= 5.0)))

    low_frag = bool(tot > 0 and prec_iso >= 0.80 and non_prec_gt5 <= 1)
    chimeric = bool(pd.notna(purity) and float(purity) < 0.70)

    is_low_sig = (orig_tier == "C_LowSignal")
    if not is_low_sig and inst == "Bruker_maXisII" and acq_mode != "Targeted_CID_2023CSV" and pd.notna(max_bp):
        if float(max_bp) < 300.0:
            is_low_sig = True

    if is_low_sig:
        tier = "C_LowSignal"
    elif low_frag:
        tier = "B2_LowFrag"
    elif chimeric:
        tier = "B1_Chimeric"
    else:
        tier = "A_High"

    return tier, round(low_cut, 4), round(prec_strict, 4), round(prec_iso, 4), len(peaks), non_prec_gt5


def cosine_ge85_noprec(p1, p2, prec_mz, tol=0.02):
    """Cross-platform >=85 Da NoPrec Cosine similarity (returns (cos, n_a, n_b))."""
    def prep(pts):
        if not pts:
            return np.zeros((0, 2), dtype=np.float64)
        a = np.array(pts, dtype=np.float64)
        d = a[:, 0] - prec_mz
        m = (a[:, 0] >= 85.0) & ((d < -0.5) | (d > 2.5))
        a = a[m]
        if len(a) == 0:
            return a
        a[:, 1] = a[:, 1] / a[:, 1].max() * 100.0
        return a

    a, b = prep(p1), prep(p2)
    na, nb = len(a), len(b)
    if na == 0 or nb == 0:
        return np.nan, na, nb
    pairs = []
    for i in range(na):
        for j in range(nb):
            if abs(a[i, 0] - b[j, 0]) <= tol:
                pairs.append((float(a[i, 1] * b[j, 1]), i, j))
    if not pairs:
        return 0.0, na, nb
    pairs.sort(reverse=True)
    ua, ub, dot = set(), set(), 0.0
    for prod, i, j in pairs:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            dot += prod
    denom = float(np.linalg.norm(a[:, 1]) * np.linalg.norm(b[:, 1]))
    return (dot / denom if denom > 0 else 0.0), na, nb


# ==============================================================================
# RT MAPPERS
# ==============================================================================
class CrossLCRTMappers:
    def __init__(self):
        ag_rt = json.load(open(AG_RT_JSON, encoding="utf-8"))
        self.br_to_ag = interp1d(ag_rt["knots_bruker_rt"], ag_rt["knots_agilent_rt"], bounds_error=False, fill_value="extrapolate")
        self.ag_to_br = interp1d(ag_rt["knots_agilent_rt"], ag_rt["knots_bruker_rt"], bounds_error=False, fill_value="extrapolate")

        ex_df = pd.read_csv(EX_RT_CURVE_CSV)
        self.br_to_ex_pos = interp1d(ex_df["bruker_rt_min"].values, ex_df["pred_exploris_pos_rt_min"].values, bounds_error=False, fill_value="extrapolate")
        self.ex_pos_to_br = interp1d(ex_df["pred_exploris_pos_rt_min"].values, ex_df["bruker_rt_min"].values, bounds_error=False, fill_value="extrapolate")
        self.br_to_ex_neg = interp1d(ex_df["bruker_rt_min"].values, ex_df["pred_exploris_neg_rt_min"].values, bounds_error=False, fill_value="extrapolate")
        self.ex_neg_to_br = interp1d(ex_df["pred_exploris_neg_rt_min"].values, ex_df["bruker_rt_min"].values, bounds_error=False, fill_value="extrapolate")

    def pred_agilent(self, br_rt):
        return round(float(self.br_to_ag(br_rt)), 3)

    def pred_exploris(self, br_rt, pol):
        fn = self.br_to_ex_pos if pol == "Pos" else self.br_to_ex_neg
        return round(float(fn(br_rt)), 3)

    def to_dionex(self, rt, inst, pol):
        if inst in ("Bruker_maXisII", "Thermo_QExactive_HF"):
            return float(rt)
        if inst == "Agilent_6546_QTOF":
            return float(self.ag_to_br(rt))
        if inst == "Thermo_Exploris240":
            return float(self.ex_pos_to_br(rt)) if pol == "Pos" else float(self.ex_neg_to_br(rt))
        return float(rt)


# ==============================================================================
# FLEXIBLE LOADERS FOR PEER FILES (#16 & #17)
# ==============================================================================
def load_splash_table():
    if not os.path.exists(SPLASH_CSV):
        raise FileNotFoundError(f"Waiting for #16 deliverable: {SPLASH_CSV}")
    df = pd.read_csv(SPLASH_CSV)
    # Normalize expected column names flexibly
    col_map = {}
    for c in df.columns:
        cl = c.lower()
        if cl in ("mz", "m/z", "theoretical_mz", "adduct_mz", "exact_mz"):
            col_map.setdefault("mz", c)
        elif cl in ("polarity", "pol", "ion_mode"):
            col_map.setdefault("pol", c)
        elif "rt" in cl and "min" in cl or cl in ("rt", "obs_rt", "paper_rt", "rt_min", "bruker_rt_min"):
            col_map.setdefault("rt", c)
        elif "name" in cl or "standard" in cl or "lipid" in cl or "compound" in cl:
            col_map.setdefault("name", c)
        elif "adduct" in cl:
            col_map.setdefault("adduct", c)
    return df, col_map


def load_solvent_table():
    if not os.path.exists(SOLVENT_CSV):
        raise FileNotFoundError(f"Waiting for #16 deliverable: {SOLVENT_CSV}")
    df = pd.read_csv(SOLVENT_CSV)
    col_map = {}
    for c in df.columns:
        cl = c.lower()
        if cl in ("mz", "m/z", "obs_mz", "exact_mz", "precursor_mz"):
            col_map.setdefault("mz", c)
        elif cl in ("polarity", "pol", "ion_mode"):
            col_map.setdefault("pol", c)
        elif "rt" in cl:
            col_map.setdefault("rt", c)
        elif "solvent" in cl or "source" in cl or "table" in cl:
            col_map.setdefault("source", c)
        elif "name" in cl or "identity" in cl or "id" in cl:
            col_map.setdefault("name", c)
    return df, col_map


def load_structures_table():
    if not os.path.exists(STRUCT_CSV):
        raise FileNotFoundError(f"Waiting for #17 deliverable: {STRUCT_CSV}")
    return pd.read_csv(STRUCT_CSV)


def load_keller_table():
    if not os.path.exists(KELLER_CSV):
        return pd.DataFrame()
    return pd.read_csv(KELLER_CSV)


def load_adduct_links_table():
    if not os.path.exists(ADDUCT_LINKS_CSV):
        return pd.DataFrame()
    return pd.read_csv(ADDUCT_LINKS_CSV)


def load_bruker2023_table():
    if not os.path.exists(BR2023_PQ):
        raise FileNotFoundError(f"Waiting for #16 deliverable: {BR2023_PQ}")
    return pd.read_parquet(BR2023_PQ)


# ==============================================================================
# MATCHING HELPERS
# ==============================================================================
def check_splash_match(mz, rt_dionex, pol, splash_df, smap):
    if len(splash_df) == 0:
        return None
    mz_col = smap["mz"]
    pol_col = smap.get("pol")
    rt_col = smap.get("rt")
    name_col = smap.get("name", splash_df.columns[0])
    add_col = smap.get("adduct")

    sub = splash_df
    if pol_col:
        sub = sub[sub[pol_col].astype(str).str.lower().str.startswith(pol.lower()[:3])]
    if len(sub) == 0:
        return None
    mzs = sub[mz_col].astype(float).values
    ppm = np.abs(mzs - mz) / mz * 1e6
    cand = np.where(ppm <= 15.0)[0]
    if len(cand) == 0:
        return None
    for idx in cand:
        r = sub.iloc[idx]
        if rt_col and pd.notna(r[rt_col]):
            if abs(float(r[rt_col]) - rt_dionex) > 1.0:
                continue
        return {
            "splash_name": clean_str(r[name_col]),
            "splash_adduct": clean_str(r[add_col]) if add_col else "",
            "splash_mz": float(r[mz_col]),
            "err_ppm": round(float((mz - float(r[mz_col])) / float(r[mz_col]) * 1e6), 2),
        }
    return None


def check_solvent_match(mz, rt_dionex, pol, solv_df, smap):
    if len(solv_df) == 0 or "mz" not in smap:
        return None
    mz_col = smap["mz"]
    pol_col = smap.get("pol")
    rt_col = smap.get("rt")
    src_col = smap.get("source")
    name_col = smap.get("name", solv_df.columns[0])

    sub = solv_df
    if pol_col:
        sub = sub[sub[pol_col].astype(str).str.lower().str.startswith(pol.lower()[:3])]
    if len(sub) == 0:
        return None
    mzs = pd.to_numeric(sub[mz_col], errors="coerce").values
    valid = np.isfinite(mzs) & (mzs > 0)
    if not np.any(valid):
        return None
    sub = sub[valid]
    mzs = mzs[valid]
    ppm = np.abs(mzs - mz) / mz * 1e6
    cand = np.where(ppm <= 15.0)[0]
    if len(cand) == 0:
        return None
    for idx in cand:
        r = sub.iloc[idx]
        if rt_col and pd.notna(r[rt_col]):
            try:
                srt = float(r[rt_col])
                if np.isfinite(srt) and abs(srt - rt_dionex) > 0.6:
                    continue
            except Exception:
                pass
        return {
            "solvent_name": f"{clean_str(r.get('solvent', ''))}_{clean_str(r.get('source_table', 'S1_S3'))}".strip("_"),
            "solvent_source": clean_str(r[src_col]) if src_col else "Paper_S1_S3",
            "solvent_mz": float(r[mz_col]),
        }
    return None


# ==============================================================================
# COMPOUND GROUPING & MONOTONIC HOMOLOGUE CHAINS
# ==============================================================================
def build_compounds_and_homologues(features_df, struct_df, adduct_links_df, keller_df):
    """
    Group ion-level features into neutral compounds (LCAT_E_CMP_0001..):
    1) Shared paper_id (from Paper 268 UBQ)
    2) Explicit adduct links from #17 new_features_known_adduct_links.csv
    3) Co-eluting adduct/dimer/in-source-loss pairs (|dRT|<=0.12 min, <=10 ppm, max cluster span <=0.20 min)
    4) >=3-member strictly monotonic-RT polymer homologue chains (PEG, PPG, PDMS, CH2)
    """
    n = len(features_df)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b, max_rt_span=0.25):
        ra, rb = find(a), find(b)
        if ra == rb:
            return False
        # Check RT span guard if max_rt_span is set
        if max_rt_span is not None:
            rts_a = [features_df.at[i, "canonical_rt_dionex_min"] for i in range(n) if find(i) == ra]
            rts_b = [features_df.at[i, "canonical_rt_dionex_min"] for i in range(n) if find(i) == rb]
            comb = rts_a + rts_b
            if max(comb) - min(comb) > max_rt_span:
                return False
        if ra < rb:
            parent[rb] = ra
        else:
            parent[ra] = rb
        return True

    # 1) Map every feature to #17 compound_key (CMP_01..CMP_33) via paper_id OR new_features_known_adduct_links.csv
    struct_by_ckey = {}
    pid_to_ckey = {}
    for _, sr in struct_df.iterrows():
        ck = clean_str(sr["compound_key"])
        pid = clean_str(sr["paper_id"])
        if ck and ck not in struct_by_ckey:
            struct_by_ckey[ck] = sr.to_dict()
        if pid and ck:
            pid_to_ckey[pid] = ck

    feat_ckey = {}
    for i in range(n):
        pid = clean_str(features_df.at[i, "paper_id"])
        if pid in pid_to_ckey:
            feat_ckey[i] = pid_to_ckey[pid]

    # Map all 47 links from #17 new_features_known_adduct_links.csv
    if len(adduct_links_df) > 0:
        for _, lr in adduct_links_df.iterrows():
            lpol = clean_str(lr["polarity"])
            lmz = float(lr["new_mz"])
            lrt = float(lr["new_rt_min"]) if pd.notna(lr.get("new_rt_min")) else np.nan
            lck = clean_str(lr["parent_compound_key"])
            lpid = clean_str(lr.get("parent_paper_ids", ""))
            ladd = clean_str(lr.get("proposed_adduct", ""))
            cand = features_df[
                (features_df["polarity"] == lpol)
                & (features_df["source_origin"] != "Paper_268_UBQ")
                & (np.abs(features_df["canonical_mz"] - lmz) / lmz * 1e6 <= 20.0)
            ]
            if pd.notna(lrt) and len(cand) > 0:
                cand = cand[np.abs(cand["canonical_rt_dionex_min"] - lrt) <= 0.45]
            for fi in cand.index:
                if lck:
                    feat_ckey[fi] = lck
                if ladd:
                    features_df.at[fi, "adduct"] = ladd
                if lpid:
                    features_df.at[fi, "known_adduct_parent_paper_id"] = lpid

    # Union rows sharing same compound_key (groups multi-adduct & Pos/Neg pairs like Irganox P0009+P0152)
    ckey_to_first = {}
    for i, ck in feat_ckey.items():
        if ck in ckey_to_first:
            union(ckey_to_first[ck], i, max_rt_span=0.8)
        else:
            ckey_to_first[ck] = i

    # Union rows sharing same non-empty paper_id (even if unannotated in Table S7)
    pid_to_first = {}
    for i in range(n):
        pid = clean_str(features_df.at[i, "paper_id"])
        if pid:
            if pid in pid_to_first:
                union(pid_to_first[pid], i, max_rt_span=0.6)
            else:
                pid_to_first[pid] = i

    # 3) Co-eluting adducts / dimers / in-source losses within same polarity (|dRT|<=0.12 min, <=10 ppm)
    POS_DIFFS = [
        ("+NH4_vs_+H", 17.02655),
        ("+Na_vs_+H", 21.98194),
        ("+K_vs_+H", 37.95588),
        ("+ACN+H_vs_+H", 41.02655),
        ("+ACN+NH4_vs_+H", 58.05310),
        ("-H2O_vs_+H", -18.01056),
        ("-NH3_vs_+H", -17.02655),
    ]
    NEG_DIFFS = [
        ("+FA-H_vs_-H", 46.00548),
        ("+Cl_vs_-H", 35.97668),
        ("+Na-2H_vs_-H", 21.98194),
        ("-H2O_vs_-H", -18.01056),
    ]
    for pol in ("Pos", "Neg"):
        sub_idxs = features_df.index[features_df["polarity"] == pol].tolist()
        mzs = features_df.loc[sub_idxs, "canonical_mz"].values
        rts = features_df.loc[sub_idxs, "canonical_rt_dionex_min"].values
        diffs = POS_DIFFS if pol == "Pos" else NEG_DIFFS
        for a_pos in range(len(sub_idxs)):
            i = sub_idxs[a_pos]
            mi, ri = mzs[a_pos], rts[a_pos]
            co = np.where((np.abs(rts - ri) <= 0.12) & (np.arange(len(sub_idxs)) > a_pos))[0]
            for b_pos in co:
                j = sub_idxs[b_pos]
                mj = mzs[b_pos]
                # Never merge two DIFFERENT known Paper IDs or different compound_keys!
                pi, pj = clean_str(features_df.at[i, "paper_id"]), clean_str(features_df.at[j, "paper_id"])
                if pi and pj and pi != pj:
                    continue
                ci_k, cj_k = feat_ckey.get(i, ""), feat_ckey.get(j, "")
                if ci_k and cj_k and ci_k != cj_k:
                    continue
                lo_m, hi_m = (mi, mj) if mi < mj else (mj, mi)
                dm = hi_m - lo_m
                tol = max(0.005, hi_m * 10e-6)
                matched = False
                for _, delta in diffs:
                    if abs(dm - abs(delta)) <= tol:
                        matched = True
                        break
                if not matched:
                    if pol == "Pos":
                        if abs(hi_m - (2 * lo_m - 1.00728)) <= tol or abs(hi_m - (2 * lo_m + 16.01927)) <= tol or abs(hi_m - (2 * lo_m + 20.97467)) <= tol:
                            matched = True
                    else:
                        if abs(hi_m - (2 * lo_m + 1.00728)) <= tol:
                            matched = True
                if matched:
                    union(i, j, max_rt_span=0.20)

    # Assign stable compound IDs sorted by (paper_id presence, canonical_rt, min_mz)
    clusters = {}
    for i in range(n):
        clusters.setdefault(find(i), []).append(i)

    ordered_roots = sorted(
        clusters.keys(),
        key=lambda r: (
            0 if any(clean_str(features_df.at[i, "paper_id"]) for i in clusters[r]) else 1,
            min(clean_str(features_df.at[i, "paper_id"]) or "ZZZZ" for i in clusters[r]),
            float(np.median([features_df.at[i, "canonical_rt_dionex_min"] for i in clusters[r]])),
            min(float(features_df.at[i, "canonical_mz"]) for i in clusters[r]),
        ),
    )

    # Build lookup from keller2008_putative_matches.csv (#17)
    keller_by_mz = []
    if len(keller_df) > 0:
        for _, kr in keller_df.iterrows():
            if pd.notna(kr.get("query_mz")):
                keller_by_mz.append({
                    "mz": float(kr["query_mz"]),
                    "rt": float(kr["query_rt_min"]) if pd.notna(kr.get("query_rt_min")) else np.nan,
                    "pol": clean_str(kr.get("polarity", "")),
                    "name": clean_str(kr.get("keller_compound", "")),
                    "formula": clean_str(kr.get("keller_formula", "")),
                })

    comp_rows = []
    root_to_cid = {}
    for cidx, root in enumerate(ordered_roots, 1):
        cid = f"LCAT_E_CMP_{cidx:04d}"
        root_to_cid[root] = cid
        members = clusters[root]
        pids = sorted(set(clean_str(features_df.at[i, "paper_id"]) for i in members if clean_str(features_df.at[i, "paper_id"])))
        pols = sorted(set(features_df.at[i, "polarity"] for i in members))
        rep_rt = round(float(np.median([features_df.at[i, "canonical_rt_dionex_min"] for i in members])), 3)
        rep_mz = round(float(min(features_df.at[i, "canonical_mz"] for i in members)), 5)

        sname, formula, smiles, inchikey, chem_class, annot_level = "", "", "", "", "unannotated", "Unannotated"
        is_mimic = False
        rec_action = "EXCLUDE_CONTAMINANT"
        ckeys = sorted(set(feat_ckey[i] for i in members if i in feat_ckey))

        if ckeys and ckeys[0] in struct_by_ckey:
            sd = struct_by_ckey[ckeys[0]]
            sname = clean_str(sd.get("structural_name", ""))
            formula = clean_str(sd.get("neutral_formula", ""))
            smiles = clean_str(sd.get("smiles", ""))
            inchikey = clean_str(sd.get("inchikey", ""))
            chem_class = clean_str(sd.get("chemical_class", "")) or "annotated_paper"
            is_mimic = bool(sd.get("is_endogenous_lipid_mimic", False))
            rec_action = clean_str(sd.get("recommended_action", "")) or ("WARN_QUANT_INTERFERENCE" if is_mimic else "EXCLUDE_CONTAMINANT")
            annot_level = "MS2_confirmed_Paper" if pids else "Known_adduct_or_TableS8_of_Paper"
        elif keller_by_mz:
            # Check MS1 putative Keller 2008 match (strictly <=5 ppm, NEVER conflated with MS2-confirmed!)
            for i in members:
                fmz = float(features_df.at[i, "canonical_mz"])
                frt = float(features_df.at[i, "canonical_rt_dionex_min"])
                fpol = features_df.at[i, "polarity"]
                for km in keller_by_mz:
                    if km["pol"] and km["pol"] != fpol:
                        continue
                    if abs(fmz - km["mz"]) / fmz * 1e6 <= 5.0 and (pd.isna(km["rt"]) or abs(frt - km["rt"]) <= 0.4):
                        sname = f"Putative_Keller2008: {km['name']}"
                        formula = km["formula"]
                        chem_class = "putative_keller2008"
                        annot_level = "MS1_putative_Keller2008"
                        break
                if annot_level != "Unannotated":
                    break

        for i in members:
            features_df.at[i, "compound_id"] = cid
            features_df.at[i, "is_endogenous_lipid_mimic"] = is_mimic
            features_df.at[i, "recommended_action"] = rec_action

        comp_rows.append({
            "compound_id": cid,
            "paper_ids": ";".join(pids),
            "polarities": ";".join(pols),
            "n_ion_features": len(members),
            "rep_mz": rep_mz,
            "canonical_rt_dionex_min": rep_rt,
            "structural_name": sname,
            "formula": formula,
            "smiles": smiles,
            "inchikey": inchikey,
            "chemical_class": chem_class,
            "annotation_level": annot_level,
            "is_endogenous_lipid_mimic": bool(is_mimic),
            "recommended_action": rec_action,
            "homologue_series_id": "",
            "homologue_step_name": "",
        })

    comp_df = pd.DataFrame(comp_rows)

    # 4) >=3-member STRICTLY MONOTONIC-RT Polymer Homologue Chains (PEG, PPG, PDMS, CH2)
    HOM_STEPS = [
        ("PPG", 58.04186),
        ("PEG", 44.02621),
        ("PDMS", 74.01885),
        ("CH2", 14.01565),
    ]
    series_counter = 0
    assigned_comp = set()

    for pol in ("Pos", "Neg"):
        # Build directly on compound-level (rep_mz, canonical_rt_dionex_min) so chain order & monotonicity
        # are 100% consistent with compounds table!
        rep_by_c = comp_df[comp_df["polarities"].str.contains(pol)].sort_values("rep_mz").reset_index(drop=True)
        cids = rep_by_c["compound_id"].values
        mzs = rep_by_c["rep_mz"].values
        rts = rep_by_c["canonical_rt_dionex_min"].values

        for hname, step in HOM_STEPS:
            # Build directed DAG: u -> v if |(mz_v - mz_u) - step| <= 0.008 Da and 0.02 <= (rt_v - rt_u) <= 3.0 min
            adj = {i: [] for i in range(len(cids))}
            in_deg = [0] * len(cids)
            for i in range(len(cids)):
                if cids[i] in assigned_comp:
                    continue
                target_mz = mzs[i] + step
                j_lo = np.searchsorted(mzs, target_mz - 0.009)
                j_hi = np.searchsorted(mzs, target_mz + 0.009)
                best_j = None
                best_score = 1e9
                for j in range(j_lo, j_hi):
                    if cids[j] in assigned_comp:
                        continue
                    dm = abs((mzs[j] - mzs[i]) - step)
                    drt = rts[j] - rts[i]
                    if dm <= 0.008 and 0.02 <= drt <= 3.0:
                        sc = dm * 100.0 + drt * 0.1
                        if sc < best_score:
                            best_score = sc
                            best_j = j
                if best_j is not None:
                    adj[i].append(best_j)
                    in_deg[best_j] += 1

            # Extract longest monotonic chains from roots (in_deg == 0)
            visited = set()
            for i in range(len(cids)):
                if in_deg[i] == 0 and adj[i] and i not in visited:
                    chain = [i]
                    cur = i
                    while adj[cur]:
                        nxt = adj[cur][0]
                        if nxt in visited or nxt in chain:
                            break
                        chain.append(nxt)
                        cur = nxt
                    if len(chain) >= 3:
                        # Double check strict RT monotonicity!
                        chain_rts = [rts[k] for k in chain]
                        if all(chain_rts[k + 1] > chain_rts[k] for k in range(len(chain_rts) - 1)):
                            series_counter += 1
                            sid = f"HOM_{pol.upper()}_{hname}_{series_counter:03d}"
                            for k in chain:
                                visited.add(k)
                                assigned_comp.add(cids[k])
                                comp_df.loc[comp_df["compound_id"] == cids[k], "homologue_series_id"] = sid
                                comp_df.loc[comp_df["compound_id"] == cids[k], "homologue_step_name"] = f"{hname}({step:.5f})"

    return comp_df, features_df


# ==============================================================================
# STANDARD LIBRARY EXPORTERS (MSP + MGF)
# ==============================================================================
def write_standard_msp_and_mgf(spec_df, feat_map, comp_map, msp_path, mgf_path, polarity):
    """
    Export strict matchms- & pyteomics-compatible MSP (RETENTIONTIME in minutes)
    and MGF (RTINSECONDS in seconds = 60 * RETENTIONTIME).
    Zero NaN/None literal strings, ascending m/z, precursor peak intact.
    """
    n_written = 0
    with open(msp_path, "w", encoding="utf-8") as fmsp, open(mgf_path, "w", encoding="utf-8") as fmgf:
        for _, s in spec_df.iterrows():
            peaks = json.loads(s["peaks_json"])
            if not peaks:
                continue
            fid = s["feature_id"]
            f = feat_map[fid]
            cid = f["compound_id"]
            c = comp_map[cid]

            pmz = float(s["precursor_mz"])
            rt_min = float(f["canonical_rt_dionex_min"])
            rt_sec = round(rt_min * 60.0, 2)
            charge = int(f["charge"]) if pd.notna(f["charge"]) and int(f["charge"]) > 0 else 1
            adduct = clean_str(f["adduct"]) or ("[M+H]+" if polarity == "Positive" else "[M-H]-")
            sname = clean_str(c["structural_name"])
            title_core = f"{s['spectrum_id']} | {fid}" + (f" | {sname}" if sname else "")
            # Sanitize title against newlines
            title_core = re.sub(r"[\r\n]+", " ", title_core).strip()

            formula = clean_str(c["formula"])
            smiles = clean_str(c["smiles"])
            inchikey = clean_str(c["inchikey"])
            paper_id = clean_str(f["paper_id"])
            action = clean_str(f["recommended_action"]) or "EXCLUDE_CONTAMINANT"
            mimic = "True" if bool(f["is_endogenous_lipid_mimic"]) else "False"
            tier = clean_str(s["quality_tier"])
            inst = clean_str(s["instrument"])
            inst_type = clean_str(s["analyzer_type"])
            ce = clean_str(s["collision_energy"])
            acq = clean_str(s["acq_mode"])

            # Build clean COMMENT without any NaN/None
            comm_parts = [
                f"LCAT_SPEC={s['spectrum_id']}",
                f"LCAT_FEAT={fid}",
                f"LCAT_CMP={cid}",
                f"QUALITY={tier}",
                f"ACTION={action}",
                f"ENDOGENOUS_MIMIC={mimic}",
                f"ACQ_MODE={acq}",
                f"CONFIDENCE={f['confidence_tier']}",
                f"N_PLATFORMS={int(f['n_platforms_detected'])}",
            ]
            if paper_id:
                comm_parts.append(f"PAPER_ID={paper_id}")
            if pd.notna(s["precursor_purity"]):
                comm_parts.append(f"PURITY={float(s['precursor_purity']):.3f}")
            if pd.notna(s["ms2_snr"]):
                comm_parts.append(f"SNR={float(s['ms2_snr']):.1f}")
            if pd.notna(s["cross_plat_ms2_max_cos"]):
                comm_parts.append(f"XPLAT_COS={float(s['cross_plat_ms2_max_cos']):.3f}")
            if pd.notna(f["rt_bruker_min"]):
                comm_parts.append(f"RT_BRUKER={float(f['rt_bruker_min']):.3f}")
            if pd.notna(f["rt_qehf_min"]):
                comm_parts.append(f"RT_QEHF={float(f['rt_qehf_min']):.3f}")
            if pd.notna(f["rt_agilent_min"]):
                comm_parts.append(f"RT_AGILENT={float(f['rt_agilent_min']):.3f}")
            if pd.notna(f["rt_exploris_min"]):
                comm_parts.append(f"RT_EXPLORIS={float(f['rt_exploris_min']):.3f}")
            if clean_str(c["homologue_series_id"]):
                comm_parts.append(f"HOMOLOGUE={clean_str(c['homologue_series_id'])}")
            if bool(f.get("solvent_overlap_flag", False)):
                comm_parts.append("SOLVENT_OVERLAP=True")
            if bool(s.get("ms2_conflict_flag", False)):
                comm_parts.append("MS2_CONFLICT=True")
            comment_str = ";".join(comm_parts)

            # ---- MSP ----
            fmsp.write(f"NAME: {title_core}\n")
            fmsp.write(f"PRECURSORMZ: {pmz:.5f}\n")
            fmsp.write(f"PRECURSORTYPE: {adduct}\n")
            fmsp.write(f"RETENTIONTIME: {rt_min:.3f}\n")
            fmsp.write(f"IONMODE: {polarity}\n")
            fmsp.write(f"INSTRUMENTTYPE: {inst_type}\n")
            fmsp.write(f"INSTRUMENT: {inst}\n")
            fmsp.write(f"COLLISIONENERGY: {ce}\n")
            if formula:
                fmsp.write(f"FORMULA: {formula}\n")
            if smiles:
                fmsp.write(f"SMILES: {smiles}\n")
            if inchikey:
                fmsp.write(f"INCHIKEY: {inchikey}\n")
            fmsp.write(f"COMMENT: {comment_str}\n")
            fmsp.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                fmsp.write(f"{m:.5f} {i:.3f}\n")
            fmsp.write("\n")

            # ---- MGF ----
            ch_sign = "+" if polarity == "Positive" else "-"
            fmgf.write("BEGIN IONS\n")
            fmgf.write(f"TITLE={title_core}\n")
            fmgf.write(f"PEPMASS={pmz:.5f}\n")
            fmgf.write(f"CHARGE={charge}{ch_sign}\n")
            fmgf.write(f"RTINSECONDS={rt_sec:.2f}\n")
            fmgf.write(f"IONMODE={polarity}\n")
            fmgf.write(f"ADDUCT={adduct}\n")
            fmgf.write(f"SPECTRUMID={s['spectrum_id']}\n")
            fmgf.write(f"FEATURE_ID={fid}\n")
            fmgf.write(f"COMPOUND_ID={cid}\n")
            fmgf.write(f"INSTRUMENTTYPE={inst_type}\n")
            fmgf.write(f"INSTRUMENT={inst}\n")
            fmgf.write(f"COLLISION_ENERGY={ce}\n")
            fmgf.write(f"QUALITY={tier}\n")
            fmgf.write(f"ACTION={action}\n")
            fmgf.write(f"ENDOGENOUS_MIMIC={mimic}\n")
            if formula:
                fmgf.write(f"FORMULA={formula}\n")
            if smiles:
                fmgf.write(f"SMILES={smiles}\n")
            if inchikey:
                fmgf.write(f"INCHIKEY={inchikey}\n")
            if paper_id:
                fmgf.write(f"PAPER_ID={paper_id}\n")
            for m, i in peaks:
                fmgf.write(f"{m:.5f} {i:.3f}\n")
            fmgf.write("END IONS\n\n")
            n_written += 1
    return n_written


def write_quarantine_msp(q_specs, msp_path):
    n = 0
    with open(msp_path, "w", encoding="utf-8") as f:
        for s in q_specs:
            peaks = s["peaks"]
            if not peaks:
                continue
            n += 1
            f.write(f"NAME: {s['artifact_id']} | {s['paper_id']} | QUARANTINE_BRUKER_QTOF_RINGING_ARTIFACT\n")
            f.write(f"PRECURSORMZ: {s['mz']:.5f}\n")
            f.write(f"PRECURSORTYPE: {s['adduct']}\n")
            f.write(f"RETENTIONTIME: {s['rt_min']:.3f}\n")
            f.write(f"IONMODE: {'Positive' if s['pol'] == 'Pos' else 'Negative'}\n")
            f.write(f"INSTRUMENTTYPE: QTOF\n")
            f.write(f"INSTRUMENT: {s['instrument']}\n")
            f.write(f"COLLISIONENERGY: {s['ce']}\n")
            f.write(f"COMMENT: QUARANTINE=True;REASON=Bruker_QTOF_Detector_Ringing_Ghost;PAPER_ID={s['paper_id']};SOURCE={s['source']}\n")
            f.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                f.write(f"{m:.5f} {i:.3f}\n")
            f.write("\n")
    return n


# ==============================================================================
# MAIN BUILDER
# ==============================================================================
def main():
    t0 = time.time()
    print("=== Building LipidCAT Eppendorf Reference Library v1 ===", flush=True)

    # 1. Load peer deliverables (#16 & #17) + RT mappers + upstream audited tables
    splash_df, splash_map = load_splash_table()
    solv_df, solv_map = load_solvent_table()
    struct_df = load_structures_table()
    keller_df = load_keller_table()
    adduct_links_df = load_adduct_links_table()
    br2023_df = load_bruker2023_table()
    rt_map = CrossLCRTMappers()

    print(
        f"Loaded peer inputs: SPLASH={len(splash_df)}, Solvent={len(solv_df)}, "
        f"Bruker2023={len(br2023_df)}, Structures={len(struct_df)}, "
        f"Keller={len(keller_df)}, AdductLinks={len(adduct_links_df)}",
        flush=True,
    )

    paper_recall = pd.read_csv(PAPER_RECALL_CSV)
    new_pos = pd.read_csv(NEW_POS_CSV)
    new_neg = pd.read_csv(NEW_NEG_CSV)

    # Load MS1 tables for exact per-platform observed m/z & RT enrichment on newly discovered features
    qe_pos_ms1 = pd.read_parquet(QE_P_MS1_PQ)
    qe_neg_ms1 = pd.read_parquet(QE_N_MS1_PQ)
    ag_pos_ms1 = pd.read_parquet(AG_P_MS1_PQ)
    ag_neg_ms1 = pd.read_parquet(AG_N_MS1_PQ)
    ex_pos_ms1 = pd.read_parquet(EX_P_MS1_PQ)
    ex_neg_ms1 = pd.read_parquet(EX_N_MS1_PQ)
    br_pos_ms1 = pd.read_parquet(BR_MS1_PQ)

    # Helper to lookup exact observed m/z & RT in a platform MS1 table
    def lookup_ms1(df, mz_col, rt_col, target_mz, target_rt, tol_ppm=15.0, tol_rt=0.6):
        mzs = df[mz_col].values
        rts = df[rt_col].values
        c = np.where((np.abs(mzs - target_mz) / target_mz * 1e6 <= tol_ppm) & (np.abs(rts - target_rt) <= tol_rt))[0]
        if len(c) == 0:
            return np.nan, np.nan
        best = c[np.argmin(np.abs(mzs[c] - target_mz))]
        return float(mzs[best]), float(rts[best])

    # 2. Construct unified ion-level features + quarantine_artifacts
    feat_rows = []
    quar_rows = []
    q_idx = 0
    pos_f_idx = 0
    neg_f_idx = 0

    def next_fid(pol):
        nonlocal pos_f_idx, neg_f_idx
        if pol == "Pos":
            pos_f_idx += 1
            return f"LCAT_E_POS_{pos_f_idx:04d}"
        neg_f_idx += 1
        return f"LCAT_E_NEG_{neg_f_idx:04d}"

    def add_quarantine(atype, pol, mz, rt_min, pid, name, adduct, reason, src):
        nonlocal q_idx
        q_idx += 1
        aid = f"LCAT_E_QUAR_{q_idx:04d}"
        quar_rows.append({
            "artifact_id": aid,
            "artifact_type": atype,
            "polarity": pol,
            "mz": round(float(mz), 5),
            "rt_dionex_min": round(float(rt_min), 3) if pd.notna(rt_min) else np.nan,
            "paper_id": clean_str(pid),
            "name": clean_str(name),
            "adduct": clean_str(adduct),
            "reason": reason,
            "source": src,
        })
        return aid

    # 2a. Paper 268 UBQ rows -> 257 real features + 11 ringing ghosts to quarantine
    for _, r in paper_recall.iterrows():
        pol = clean_str(r["polarity"])
        pid = clean_str(r["contaminant_id"])
        pmz = float(r["paper_mz"])
        prt = float(r["paper_rt"])
        adduct = clean_str(r["adduct"])
        pname = clean_str(r["name"])

        is_ghost = bool(r["is_ghost"]) or any(
            (pol == gp and pid == gpid and abs(pmz - gmz) < 0.01) for gp, gpid, gmz in RINGING_GHOST_KEYS
        )
        if is_ghost:
            add_quarantine(
                "bruker_qtof_ringing_ghost", pol, pmz, prt, pid, pname, adduct,
                "Confirmed Bruker Q-TOF detector ringing artifact; vanishes on QE HF Orbitrap, Exploris 240 Orbitrap, and Agilent 6546 Q-TOF",
                "Paper_268_UBQ",
            )
            continue

        # Double-check SPLASH (should be 0 in Paper 257 UBQ!)
        sp = check_splash_match(pmz, prt, pol, splash_df, splash_map)
        if sp is not None:
            add_quarantine(
                "splash_internal_standard", pol, pmz, prt, pid, sp["splash_name"], sp["splash_adduct"],
                f"Matched SPLASH deuterated lipid standard ({sp['splash_name']}, {sp['err_ppm']} ppm)",
                "Paper_268_UBQ_SPLASH_Check",
            )
            continue

        # Reconstruct observed m/z from ppm where detected (Orbitrap-anchored sub-ppm consensus!)
        obs_mzs = []  # (mz, weight)
        for pcol, det_col, w in [
            ("exploris_ppm", "exploris_det", 4.0),
            ("agilent_ppm", "agilent_eic", 2.0),
            ("qehf_ppm", "qehf_det", 1.5),
            ("bruker_ppm", "bruker_det", 1.0),
        ]:
            if bool(r.get(det_col, False)) and pd.notna(r.get(pcol)):
                mz_i = pmz * (1.0 + float(r[pcol]) * 1e-6)
                obs_mzs.append((mz_i, w))
        canon_mz = float(np.average([x[0] for x in obs_mzs], weights=[x[1] for x in obs_mzs])) if obs_mzs else pmz

        rt_br = float(r["bruker_rt"]) if pd.notna(r.get("bruker_rt")) else np.nan
        rt_qe = float(r["qehf_rt"]) if pd.notna(r.get("qehf_rt")) else np.nan
        rt_ag = float(r["agilent_rt"]) if pd.notna(r.get("agilent_rt")) else np.nan
        rt_ex = float(r["exploris_rt"]) if pd.notna(r.get("exploris_rt")) else np.nan

        canon_rt = rt_br if pd.notna(rt_br) else (rt_qe if pd.notna(rt_qe) else prt)
        ag_src = "observed" if pd.notna(rt_ag) else "lowess_predicted"
        ex_src = "observed" if pd.notna(rt_ex) else "lowess_predicted"
        if pd.isna(rt_ag):
            rt_ag = rt_map.pred_agilent(canon_rt)
        if pd.isna(rt_ex):
            rt_ex = rt_map.pred_exploris(canon_rt, pol)

        plats = []
        if bool(r["bruker_det"]):
            plats.append("Bruker_maXisII")
        if bool(r["qehf_det"]):
            plats.append("Thermo_QExactive_HF")
        if bool(r["agilent_eic"]) or bool(r["agilent_feat"]):
            plats.append("Agilent_6546_QTOF")
        if bool(r["exploris_det"]):
            plats.append("Thermo_Exploris240")

        # Solvent overlap check (keep Paper UBQ in features with solvent_overlap_flag=True)
        solv = check_solvent_match(canon_mz, canon_rt, pol, solv_df, solv_map)
        solv_flag = solv is not None
        if solv_flag:
            add_quarantine(
                "paper_solvent_contaminant_overlap", pol, canon_mz, canon_rt, pid,
                solv["solvent_name"], adduct,
                f"Paper UBQ feature overlaps solvent contaminant ({solv['solvent_source']}); retained in features with solvent_overlap_flag=True",
                solv["solvent_source"],
            )

        ch = 2 if "2+" in adduct or "2-" in adduct else 1
        feat_rows.append({
            "feature_id": next_fid(pol),
            "compound_id": "",
            "polarity": pol,
            "source_origin": "Paper_268_UBQ",
            "paper_id": pid,
            "known_adduct_parent_paper_id": "",
            "canonical_mz": round(canon_mz, 5),
            "paper_mz": round(pmz, 5),
            "charge": ch,
            "adduct": adduct,
            "canonical_rt_dionex_min": round(canon_rt, 3),
            "rt_bruker_min": round(rt_br, 3) if pd.notna(rt_br) else np.nan,
            "rt_qehf_min": round(rt_qe, 3) if pd.notna(rt_qe) else np.nan,
            "rt_agilent_min": round(rt_ag, 3),
            "rt_agilent_source": ag_src,
            "rt_exploris_min": round(rt_ex, 3),
            "rt_exploris_source": ex_src,
            "n_platforms_detected": len(plats),
            "platforms_list": ";".join(plats),
            "blank_evidence_tier": "Strong_MultiPlat_SameDayBlk" if (bool(r["bruker_det"]) and bool(r["qehf_det"])) else "Paper_UBQ_Curated",
            "solvent_overlap_flag": solv_flag,
            "solvent_overlap_source": solv["solvent_source"] if solv_flag else "",
            "is_endogenous_lipid_mimic": False,
            "recommended_action": "EXCLUDE_CONTAMINANT",
            "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
            "n_spectra_total": 0,
            "n_spectra_AHigh": 0,
            "best_ms2_tier": "D_NoMS2",
            "ms2_conflict_flag": False,
        })

    # Track Paper 257 UBQ positions for dedup against newly discovered features
    paper_pos_arr = [(f["canonical_mz"], f["canonical_rt_dionex_min"]) for f in feat_rows if f["polarity"] == "Pos"]
    paper_neg_arr = [(f["canonical_mz"], f["canonical_rt_dionex_min"]) for f in feat_rows if f["polarity"] == "Neg"]

    # 2b. Newly discovered >=3-platform Pos & Neg features (with SPLASH decontamination!)
    n_splash_caught = 0
    n_paper_dedup = 0
    for pol, ndf in [("Pos", new_pos), ("Neg", new_neg)]:
        p_arr = paper_pos_arr if pol == "Pos" else paper_neg_arr
        qe_m = qe_pos_ms1 if pol == "Pos" else qe_neg_ms1
        ag_m = ag_pos_ms1 if pol == "Pos" else ag_neg_ms1
        ex_m = ex_pos_ms1 if pol == "Pos" else ex_neg_ms1

        for _, r in ndf.iterrows():
            mz0 = float(r["mz"])
            rt0 = float(r["bruker_rt"]) if pol == "Pos" else float(r["qehf_rt"])

            # SPLASH decontamination (ZERO leak!)
            sp = check_splash_match(mz0, rt0, pol, splash_df, splash_map)
            if sp is not None:
                n_splash_caught += 1
                add_quarantine(
                    "splash_internal_standard", pol, mz0, rt0, "", sp["splash_name"], sp["splash_adduct"],
                    f"SPLASH Lipidomix deuterated internal standard spiked in E27n30 ({sp['splash_name']} {sp['splash_adduct']}, {sp['err_ppm']} ppm); excluded from features",
                    f"Newly_Discovered_{pol}",
                )
                continue

            # Dedup against Paper 257 UBQ
            if any(abs(mz0 - pm) / pm * 1e6 <= 15.0 and abs(rt0 - prt) <= 0.45 for pm, prt in p_arr):
                n_paper_dedup += 1
                continue

            # Lookup exact observed m/z & RT across platforms for Orbitrap-anchored canonical_mz
            rt_br = rt0 if (pol == "Pos" and bool(r.get("in_bruker", False))) else np.nan
            mz_br = mz0 if pd.notna(rt_br) else np.nan

            mz_qe, rt_qe = lookup_ms1(qe_m, "mz", "rt_min", mz0, rt0, 15.0, 0.5) if bool(r.get("in_qehf", False)) else (np.nan, np.nan)
            pred_ag = rt_map.pred_agilent(rt0)
            mz_ag, rt_ag = lookup_ms1(ag_m, "mz", "rt_min", mz0, pred_ag, 15.0, 0.6) if bool(r.get("in_agilent", False)) else (np.nan, np.nan)
            pred_ex = rt_map.pred_exploris(rt0, pol)
            mz_ex, rt_ex = lookup_ms1(ex_m, "mz", "rt_min", mz0, pred_ex, 15.0, 0.9) if bool(r.get("in_exploris", False)) else (np.nan, np.nan)

            obs_mzs = []
            if pd.notna(mz_ex):
                obs_mzs.append((mz_ex, 4.0))
            if pd.notna(mz_ag):
                obs_mzs.append((mz_ag, 2.0))
            if pd.notna(mz_qe):
                obs_mzs.append((mz_qe, 1.5))
            if pd.notna(mz_br):
                obs_mzs.append((mz_br, 1.0))
            canon_mz = float(np.average([x[0] for x in obs_mzs], weights=[x[1] for x in obs_mzs])) if obs_mzs else mz0
            canon_rt = rt_br if pd.notna(rt_br) else (rt_qe if pd.notna(rt_qe) else rt0)

            ag_src = "observed" if pd.notna(rt_ag) else "lowess_predicted"
            ex_src = "observed" if pd.notna(rt_ex) else "lowess_predicted"
            if pd.isna(rt_ag):
                rt_ag = pred_ag
            if pd.isna(rt_ex):
                rt_ex = pred_ex

            plats = []
            if bool(r.get("in_bruker", False)) or bool(r.get("in_bruker_dda", False)):
                plats.append("Bruker_maXisII")
            if bool(r.get("in_qehf", False)):
                plats.append("Thermo_QExactive_HF")
            if bool(r.get("in_agilent", False)):
                plats.append("Agilent_6546_QTOF")
            if bool(r.get("in_exploris", False)):
                plats.append("Thermo_Exploris240")

            # Blank evidence tier
            if pol == "Pos":
                fc_br = float(r["bruker_fc_e27"]) if pd.notna(r.get("bruker_fc_e27")) else 0.0
                fc_qe = float(r["qehf_max_fc"]) if pd.notna(r.get("qehf_max_fc")) else np.nan
                if fc_br >= 2.0 and pd.notna(fc_qe) and fc_qe >= 2.0:
                    blk_tier = "Strong_MultiPlat_SameDayBlk"
                elif fc_br >= 2.0 or (pd.notna(fc_qe) and fc_qe >= 2.0):
                    blk_tier = "SinglePlat_SameDayBlk"
                else:
                    blk_tier = "MultiPlat_NoPairedBlk"
            else:
                fc_ag = float(r["agilent_fc_e27"]) if pd.notna(r.get("agilent_fc_e27")) else 0.0
                fc_qe = float(r["qehf_max_fc"]) if pd.notna(r.get("qehf_max_fc")) else np.nan
                if fc_ag >= 2.0 and pd.notna(fc_qe) and fc_qe >= 2.0:
                    blk_tier = "Strong_MultiPlat_SameDayBlk"
                elif fc_ag >= 2.0 or (pd.notna(fc_qe) and fc_qe >= 2.0):
                    blk_tier = "SinglePlat_SameDayBlk"
                else:
                    blk_tier = "MultiPlat_NoPairedBlk"

            # Solvent check
            solv = check_solvent_match(canon_mz, canon_rt, pol, solv_df, solv_map)
            solv_flag = solv is not None
            if solv_flag:
                add_quarantine(
                    "paper_solvent_contaminant_overlap", pol, canon_mz, canon_rt, "",
                    solv["solvent_name"], "",
                    f"Multi-platform feature overlaps solvent contaminant ({solv['solvent_source']}); flagged solvent_overlap_flag=True",
                    solv["solvent_source"],
                )

            feat_rows.append({
                "feature_id": next_fid(pol),
                "compound_id": "",
                "polarity": pol,
                "source_origin": f"Newly_Discovered_ge3Plat_{pol}",
                "paper_id": "",
                "known_adduct_parent_paper_id": "",
                "canonical_mz": round(canon_mz, 5),
                "paper_mz": np.nan,
                "charge": 1,
                "adduct": "[M+H]+" if pol == "Pos" else "[M-H]-",
                "canonical_rt_dionex_min": round(canon_rt, 3),
                "rt_bruker_min": round(rt_br, 3) if pd.notna(rt_br) else np.nan,
                "rt_qehf_min": round(rt_qe, 3) if pd.notna(rt_qe) else np.nan,
                "rt_agilent_min": round(rt_ag, 3),
                "rt_agilent_source": ag_src,
                "rt_exploris_min": round(rt_ex, 3),
                "rt_exploris_source": ex_src,
                "n_platforms_detected": len(plats),
                "platforms_list": ";".join(plats),
                "blank_evidence_tier": blk_tier,
                "solvent_overlap_flag": solv_flag,
                "solvent_overlap_source": solv["solvent_source"] if solv_flag else "",
                "is_endogenous_lipid_mimic": False,
                "recommended_action": "EXCLUDE_CONTAMINANT",
                "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
                "n_spectra_total": 0,
                "n_spectra_AHigh": 0,
                "best_ms2_tier": "D_NoMS2",
                "ms2_conflict_flag": False,
            })

    # 2c. Ensure all 21 Paper Table S22 endogenous lipid mimics are present (adds CMP_33 FA 22:1 from Table S22 verified on Exploris)
    existing_pids = set(f["paper_id"] for f in feat_rows if f["paper_id"])
    existing_link_ckeys = set(adduct_links_df["parent_compound_key"].dropna().astype(str)) if len(adduct_links_df) > 0 else set()
    for _, sr in struct_df[struct_df["is_endogenous_lipid_mimic"] == True].iterrows():
        spid = clean_str(sr["paper_id"])
        sck = clean_str(sr["compound_key"])
        if spid in existing_pids or sck in existing_link_ckeys:
            continue
        spol = clean_str(sr["polarity"])
        smz = float(sr["obs_exploris_mz"]) if pd.notna(sr.get("obs_exploris_mz")) else float(sr["exact_adduct_mz"])
        srt = float(sr["paper_rt_min"])
        # Check presence on QE HF / Agilent / Exploris Neg MS1
        qe_m = qe_pos_ms1 if spol == "Pos" else qe_neg_ms1
        ag_m = ag_pos_ms1 if spol == "Pos" else ag_neg_ms1
        ex_m = ex_pos_ms1 if spol == "Pos" else ex_neg_ms1
        mz_qe, rt_qe = lookup_ms1(qe_m, "mz", "rt_min", smz, srt, 15.0, 0.6)
        pred_ag = rt_map.pred_agilent(srt)
        mz_ag, rt_ag = lookup_ms1(ag_m, "mz", "rt_min", smz, pred_ag, 15.0, 0.7)
        pred_ex = rt_map.pred_exploris(srt, spol)
        mz_ex, rt_ex = lookup_ms1(ex_m, "mz", "rt_min", smz, pred_ex, 15.0, 0.9)
        plats = []
        if pd.notna(mz_qe): plats.append("Thermo_QExactive_HF")
        if pd.notna(mz_ag): plats.append("Agilent_6546_QTOF")
        if pd.notna(mz_ex) or pd.notna(sr.get("obs_exploris_mz")): plats.append("Thermo_Exploris240")
        ag_src = "observed" if pd.notna(rt_ag) else "lowess_predicted"
        ex_src = "observed" if pd.notna(rt_ex) else ("observed" if pd.notna(sr.get("obs_exploris_rt_min")) else "lowess_predicted")
        if pd.isna(rt_ex) and pd.notna(sr.get("obs_exploris_rt_min")):
            rt_ex = float(sr["obs_exploris_rt_min"])
        feat_rows.append({
            "feature_id": next_fid(spol),
            "compound_id": "",
            "polarity": spol,
            "source_origin": "Paper_TableS22_EndogenousMimic",
            "paper_id": spid,
            "known_adduct_parent_paper_id": "",
            "canonical_mz": round(smz, 5),
            "paper_mz": round(float(sr["exact_adduct_mz"]), 5),
            "charge": int(sr["charge"]) if pd.notna(sr.get("charge")) else 1,
            "adduct": clean_str(sr["adduct"]),
            "canonical_rt_dionex_min": round(srt, 3),
            "rt_bruker_min": np.nan,
            "rt_qehf_min": round(rt_qe, 3) if pd.notna(rt_qe) else np.nan,
            "rt_agilent_min": round(rt_ag, 3) if pd.notna(rt_ag) else pred_ag,
            "rt_agilent_source": ag_src,
            "rt_exploris_min": round(rt_ex, 3) if pd.notna(rt_ex) else pred_ex,
            "rt_exploris_source": ex_src,
            "n_platforms_detected": max(1, len(plats)),
            "platforms_list": ";".join(plats) if plats else "Thermo_Exploris240",
            "blank_evidence_tier": "Paper_UBQ_Curated",
            "solvent_overlap_flag": False,
            "solvent_overlap_source": "",
            "is_endogenous_lipid_mimic": True,
            "recommended_action": "WARN_QUANT_INTERFERENCE",
            "confidence_tier": "T3_SinglePlat_HighQual",
            "n_spectra_total": 0,
            "n_spectra_AHigh": 0,
            "best_ms2_tier": "D_NoMS2",
            "ms2_conflict_flag": False,
        })

    features_df = pd.DataFrame(feat_rows)
    print(
        f"Features built: total={len(features_df)} (Pos={(features_df['polarity']=='Pos').sum()}, Neg={(features_df['polarity']=='Neg').sum()}) | "
        f"SPLASH excluded={n_splash_caught}, Paper dedup={n_paper_dedup}, Quarantine rows={len(quar_rows)}",
        flush=True,
    )

    # 3. Group into compounds + >=3-member monotonic homologue chains + #17 structural annotations
    comp_df, features_df = build_compounds_and_homologues(features_df, struct_df, adduct_links_df, keller_df)
    print(
        f"Compounds built: {len(comp_df)} | Endogenous mimics (WARN_QUANT_INTERFERENCE): {comp_df['is_endogenous_lipid_mimic'].sum()} compounds "
        f"({features_df['is_endogenous_lipid_mimic'].sum()} ion features) | "
        f"Homologue series: {comp_df[comp_df['homologue_series_id']!='']['homologue_series_id'].nunique()} chains "
        f"({(comp_df['homologue_series_id']!='').sum()} compounds)",
        flush=True,
    )

    # 4. Collect & sanitize ALL child MS2 spectra from ALL 4 platforms + cleaned 2023 Bruker CSV!
    # Build fast feature index by polarity
    feat_by_pol = {}
    for pol in ("Pos", "Neg"):
        sub = features_df[features_df["polarity"] == pol]
        feat_by_pol[pol] = (
            sub.index.values,
            sub["canonical_mz"].values,
            sub["canonical_rt_dionex_min"].values,
            sub["paper_id"].values,
            sub["feature_id"].values,
        )

    def match_feature(pol, pmz, rt_dionex, paper_id="", tol_ppm=20.0, tol_rt=0.65):
        idxs, mzs, rts, pids, fids = feat_by_pol[pol]
        # Priority 1: exact paper_id + close m/z (prevents isomer confusion on targeted runs!)
        if paper_id:
            p_cand = np.where((pids == paper_id) & (np.abs(mzs - pmz) / pmz * 1e6 <= 30.0))[0]
            if len(p_cand) > 0:
                best = p_cand[np.argmin(np.abs(mzs[p_cand] - pmz))]
                return fids[best]
        # Priority 2: m/z + Dionex RT window
        cand = np.where((np.abs(mzs - pmz) / pmz * 1e6 <= tol_ppm) & (np.abs(rts - rt_dionex) <= tol_rt))[0]
        if len(cand) == 0:
            return None
        scores = (np.abs(mzs[cand] - pmz) / pmz * 1e6) / 10.0 + np.abs(rts[cand] - rt_dionex) * 2.0
        return fids[cand[np.argmin(scores)]]

    raw_specs = []
    quar_specs = []
    quar_ghost_lookup = {
        (q["polarity"], q["paper_id"], round(q["mz"], 1)): q
        for q in quar_rows if q["artifact_type"] == "bruker_qtof_ringing_ghost"
    }

    def ingest_spectrum(pol, inst, analyzer, acq_mode, ce, pmz, rt_obs, raw_peaks, purity, snr, max_bp, orig_tier, src_id, paper_id=""):
        # Check if this belongs to one of the 11 quarantined Bruker ringing ghosts!
        gkey = (pol, clean_str(paper_id), round(pmz, 1))
        if gkey in quar_ghost_lookup:
            sp_q = sanitize_spectrum(raw_peaks, pmz, instrument=inst)
            if sp_q:
                qinfo = quar_ghost_lookup[gkey]
                quar_specs.append({
                    "artifact_id": qinfo["artifact_id"], "paper_id": qinfo["paper_id"],
                    "pol": pol, "mz": pmz, "rt_min": qinfo["rt_dionex_min"],
                    "adduct": qinfo["adduct"], "instrument": inst, "ce": ce,
                    "source": src_id, "peaks": sp_q,
                })
            return

        rt_dionex = rt_map.to_dionex(rt_obs, inst, pol)
        tol_rt = 0.85 if inst == "Thermo_Exploris240" else 0.65
        fid = match_feature(pol, pmz, rt_dionex, paper_id=clean_str(paper_id), tol_ppm=20.0, tol_rt=tol_rt)
        if fid is None:
            return

        peaks = sanitize_spectrum(raw_peaks, pmz, instrument=inst)
        if not peaks:
            return

        tier, low_cut, p_strict, p_iso, n_pks, n_nonprec5 = recompute_spectrum_metrics_and_tier(
            peaks, pmz, purity, snr, max_bp, orig_tier, inst, acq_mode=acq_mode
        )
        if tier == "D_NoMS2":
            return

        raw_specs.append({
            "feature_id": fid,
            "polarity": pol,
            "instrument": inst,
            "analyzer_type": analyzer,
            "acq_mode": acq_mode,
            "collision_energy": ce,
            "precursor_mz": round(float(pmz), 5),
            "obs_rt_min": round(float(rt_obs), 3),
            "dionex_rt_min": round(float(rt_dionex), 3),
            "quality_tier": tier,
            "precursor_purity": round(float(purity), 4) if pd.notna(purity) else np.nan,
            "ms2_snr": round(float(snr), 2) if pd.notna(snr) else np.nan,
            "max_ms2_bp": round(float(max_bp), 1) if pd.notna(max_bp) else np.nan,
            "low_mass_cutoff_da": low_cut,
            "precursor_int_frac": p_strict,
            "precursor_iso_frac": p_iso,
            "n_peaks": n_pks,
            "n_non_prec_gt5pct": n_nonprec5,
            "source_spectrum_id": clean_str(src_id),
            "peaks_json": json.dumps(peaks),
        })

    # 4a. Bruker 2024 Targeted CID40 (Pos)
    df_bt = pd.read_parquet(BR_TGT40_PQ)
    for idx, r in df_bt.iterrows():
        pmz = float(r["ms1_mz"]) if pd.notna(r.get("ms1_mz")) else (float(r["obs_prec_mz"]) if pd.notna(r.get("obs_prec_mz")) else float(r["target_mz"]))
        rt = float(r["apex_rt_min"]) if pd.notna(r.get("apex_rt_min")) else float(r["sched_rt_min"])
        orig_t = "C_LowSignal" if r.get("status") != "ok" else "A_High"
        # Match ghost by m/z+rt if needed
        pid_g = ""
        for gp, gpid, gmz in RINGING_GHOST_KEYS:
            if gp == "Pos" and abs(pmz - gmz) < 0.03:
                pid_g = gpid
                break
        ingest_spectrum("Pos", "Bruker_maXisII", "QTOF", "Targeted_CID", "CID40", pmz, rt, r["consensus_ms2"], r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan), orig_t, f"BR24_Tgt_{idx+1:03d}", paper_id=pid_g)

    # 4b. Bruker 2024 DDA Pos & Neg (CID20 & CID40)
    for pol, pth in [("Pos", BR_DDAP_PQ), ("Neg", BR_DDAN_PQ)]:
        df_bd = pd.read_parquet(pth)
        for _, r in df_bd.iterrows():
            ce = clean_str(r["ce"])
            orig_t = "C_LowSignal" if r.get("status") != "ok" else "A_High"
            ingest_spectrum(pol, "Bruker_maXisII", "QTOF", "DDA_CID", ce, float(r["precursor_mz"]), float(r["rt_min"]), r["consensus_ms2"], r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan), orig_t, r["dda_id"])

    # 4c. Bruker 2023 Cleaned CSV (Pos & Neg, CID 20/40/60 eV from #16!)
    for idx, r in br2023_df.iterrows():
        pol = "Pos" if str(r["polarity"]).lower().startswith("p") else "Neg"
        pid = clean_str(r["paper_id"])
        pmz = float(r["precursor_mz"]) if pd.notna(r["precursor_mz"]) else float(r["target_mz"])
        rt = float(r["apex_rt_min"]) if pd.notna(r["apex_rt_min"]) else float(r["paper_rt_min"])
        ce_norm = clean_str(r["collision_energy"])
        orig_t = clean_str(r["quality_tier"])
        ingest_spectrum(
            pol, "Bruker_maXisII", "QTOF", "Targeted_CID_2023CSV", ce_norm, pmz, rt,
            r["consensus_ms2"], np.nan, r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan),
            orig_t, f"BR23_{pol}_{ce_norm}_{idx+1:04d}", paper_id=pid
        )

    # 4d. Thermo QE HF Stage B (Pos & Neg, sHCD15-20-25 & sHCD35-40-45)
    for pol, ce_name, pth in [
        ("Pos", "sHCD15-20-25", QE_P20_PQ),
        ("Pos", "sHCD35-40-45", QE_P40_PQ),
        ("Neg", "sHCD15-20-25", QE_N20_PQ),
        ("Neg", "sHCD35-40-45", QE_N40_PQ),
    ]:
        df_q = pd.read_parquet(pth)
        for _, r in df_q.iterrows():
            ingest_spectrum(pol, "Thermo_QExactive_HF", "Orbitrap", "Windowed_DDA_sHCD", ce_name, float(r["precursor_mz"]), float(r["rt_min"]), r["consensus_ms2"], r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan), r["quality_tier"], r["ms2_id"], paper_id=clean_str(r.get("paper_ubq_id", "")))

    # 4e. Agilent 6546 Targeted CID40 (Pos & Neg)
    for pol, pth in [("Pos", AG_P40_PQ), ("Neg", AG_N40_PQ)]:
        df_a = pd.read_parquet(pth)
        for idx, r in df_a.iterrows():
            pmz = float(r["ref_prec_mz"]) if pd.notna(r.get("ref_prec_mz")) else float(r["target_mz"])
            rt = float(r["apex_rt_min"]) if pd.notna(r.get("apex_rt_min")) else float(r["sched_rt_min"])
            ingest_spectrum(pol, "Agilent_6546_QTOF", "QTOF", "Targeted_CID", "CID40", pmz, rt, r["consensus_ms2"], r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan), r["quality_tier"], f"AG_{pol}_Tgt_{idx+1:03d}", paper_id=clean_str(r.get("contaminant_id", "")))

    # 4f. Thermo Exploris 240 Targeted sHCD30-40-50 (Pos Master & Neg E27)
    for pol, pth in [("Pos", EX_P_MS2_PQ), ("Neg", EX_N_MS2_PQ)]:
        df_e = pd.read_parquet(pth)
        for _, r in df_e.iterrows():
            pmz = float(r["precursor_mz"]) if pd.notna(r.get("precursor_mz")) else float(r["target_mz"])
            rt = float(r["apex_rt_min"]) if pd.notna(r.get("apex_rt_min")) else float(r["sched_rt_min"])
            ingest_spectrum(pol, "Thermo_Exploris240", "Orbitrap", "Targeted_sHCD", "sHCD30-40-50", pmz, rt, r["consensus_ms2"], r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan), r["quality_tier"], r["ms2_id"], paper_id=clean_str(r.get("contaminant_id", "")))

    spec_df = pd.DataFrame(raw_specs)
    # Deduplicate exact (feature_id, instrument, acq_mode, collision_energy) keeping best tier -> highest max_ms2_bp
    tier_rank = {"A_High": 4, "B1_Chimeric": 3, "B2_LowFrag": 2, "C_LowSignal": 1}
    spec_df["_tr"] = spec_df["quality_tier"].map(tier_rank).fillna(0)
    spec_df = spec_df.sort_values(["feature_id", "instrument", "acq_mode", "collision_energy", "_tr", "max_ms2_bp"], ascending=[True, True, True, True, False, False])
    spec_df = spec_df.drop_duplicates(subset=["feature_id", "instrument", "acq_mode", "collision_energy"], keep="first").drop(columns=["_tr"]).reset_index(drop=True)

    # 5. Cross-platform MS2 agreement & MS2-Verified Isomer Guard (~40 eV A_High pairs)
    spec_df["cross_plat_ms2_max_cos"] = np.nan
    spec_df["ms2_conflict_flag"] = False
    spec_df["is_primary_representative"] = False

    CE40_SET = {"CID40", "sHCD35-40-45", "sHCD30-40-50"}
    f_mz_map = dict(zip(features_df["feature_id"], features_df["canonical_mz"]))
    n_conflicts = 0

    for fid, grp in spec_df.groupby("feature_id"):
        pmz = f_mz_map[fid]
        a40 = grp[(grp["quality_tier"] == "A_High") & (grp["collision_energy"].isin(CE40_SET))]
        if len(a40) >= 2 and a40["instrument"].nunique() >= 2:
            idxs = a40.index.tolist()
            pks_cache = {i: json.loads(spec_df.at[i, "peaks_json"]) for i in idxs}
            for i in idxs:
                inst_i = spec_df.at[i, "instrument"]
                other_cos = []
                other_inf_cos = []
                for j in idxs:
                    if spec_df.at[j, "instrument"] == inst_i:
                        continue
                    cval, na, nb = cosine_ge85_noprec(pks_cache[i], pks_cache[j], pmz)
                    if pd.notna(cval):
                        other_cos.append(cval)
                        if na >= 3 and nb >= 3:
                            other_inf_cos.append(cval)
                if other_cos:
                    spec_df.at[i, "cross_plat_ms2_max_cos"] = round(float(max(other_cos)), 4)
                if other_inf_cos and max(other_inf_cos) < 0.30:
                    spec_df.at[i, "ms2_conflict_flag"] = True
                    n_conflicts += 1

        # Select primary representative spectrum per feature (prefer non-conflicted A_High ~40 eV with highest xplat_cos & SNR)
        cand = grp[grp["quality_tier"] == "A_High"]
        if len(cand) > 0:
            non_conf = cand[~spec_df.loc[cand.index, "ms2_conflict_flag"]]
            pool = non_conf if len(non_conf) > 0 else cand
            best_i = max(
                pool.index,
                key=lambda i: (
                    1 if spec_df.at[i, "collision_energy"] in CE40_SET else 0,
                    0 if spec_df.at[i, "acq_mode"] == "Targeted_CID_2023CSV" else 1,
                    float(spec_df.at[i, "cross_plat_ms2_max_cos"]) if pd.notna(spec_df.at[i, "cross_plat_ms2_max_cos"]) else -1.0,
                    float(spec_df.at[i, "precursor_purity"]) if pd.notna(spec_df.at[i, "precursor_purity"]) else 0.5,
                    float(spec_df.at[i, "ms2_snr"]) if pd.notna(spec_df.at[i, "ms2_snr"]) else 0.0,
                ),
            )
            spec_df.at[best_i, "is_primary_representative"] = True

    spec_df.insert(0, "spectrum_id", [f"LCAT_E_SPEC_{i+1:05d}" for i in range(len(spec_df))])

    # Update feature-level MS2 summaries & final confidence_tier
    for fid, grp in spec_df.groupby("feature_id"):
        f_idx = features_df.index[features_df["feature_id"] == fid][0]
        n_tot = len(grp)
        n_a = int((grp["quality_tier"] == "A_High").sum())
        has_conf = bool(grp["ms2_conflict_flag"].any())
        best_t = max(grp["quality_tier"], key=lambda t: tier_rank.get(t, 0))
        features_df.at[f_idx, "n_spectra_total"] = n_tot
        features_df.at[f_idx, "n_spectra_AHigh"] = n_a
        features_df.at[f_idx, "best_ms2_tier"] = best_t
        features_df.at[f_idx, "ms2_conflict_flag"] = has_conf

        n_plat = int(features_df.at[f_idx, "n_platforms_detected"])
        plist = features_df.at[f_idx, "platforms_list"]
        has_qtof = ("Bruker_maXisII" in plist) or ("Agilent_6546_QTOF" in plist)
        has_orbi = ("Thermo_QExactive_HF" in plist) or ("Thermo_Exploris240" in plist)
        n_a_clean = int(((grp["quality_tier"] == "A_High") & (~grp["ms2_conflict_flag"])).sum())
        if (n_plat >= 3 or (n_plat >= 2 and has_qtof and has_orbi)) and n_a_clean >= 1:
            features_df.at[f_idx, "confidence_tier"] = "T1_Gold_MultiPlat"
        elif clean_str(features_df.at[f_idx, "paper_id"]) or n_plat >= 3:
            features_df.at[f_idx, "confidence_tier"] = "T2_Verified_UBQ_or_MultiPlat"
        else:
            features_df.at[f_idx, "confidence_tier"] = "T3_SinglePlat_HighQual"

    quar_df = pd.DataFrame(quar_rows)
    print(
        f"Spectra built: total={len(spec_df)} | tiers={spec_df['quality_tier'].value_counts().to_dict()} | "
        f"ms2_conflict_flag={n_conflicts} | features T1={(features_df['confidence_tier']=='T1_Gold_MultiPlat').sum()}, "
        f"T2={(features_df['confidence_tier']=='T2_Verified_UBQ_or_MultiPlat').sum()}",
        flush=True,
    )

    # 6. Export Parquet & CSV tables
    for name, df in [
        ("compounds", comp_df),
        ("features", features_df),
        ("spectra", spec_df),
        ("quarantine_artifacts", quar_df),
    ]:
        df.to_parquet(os.path.join(TABLES_DIR, f"{name}.parquet"), index=False)
        df.to_csv(os.path.join(TABLES_DIR, f"{name}.csv"), index=False)

    # 7. Export normalized SQLite database with explicit PRIMARY & FOREIGN KEYs
    if os.path.exists(SQLITE_PATH):
        os.remove(SQLITE_PATH)
    conn = sqlite3.connect(SQLITE_PATH)
    conn.execute("PRAGMA foreign_keys = ON;")
    conn.executescript(
        """
        CREATE TABLE compounds (
            compound_id TEXT PRIMARY KEY,
            paper_ids TEXT,
            polarities TEXT,
            n_ion_features INTEGER,
            rep_mz REAL,
            canonical_rt_dionex_min REAL,
            structural_name TEXT,
            formula TEXT,
            smiles TEXT,
            inchikey TEXT,
            chemical_class TEXT,
            annotation_level TEXT,
            is_endogenous_lipid_mimic INTEGER,
            recommended_action TEXT,
            homologue_series_id TEXT,
            homologue_step_name TEXT
        );
        CREATE TABLE features (
            feature_id TEXT PRIMARY KEY,
            compound_id TEXT NOT NULL REFERENCES compounds(compound_id),
            polarity TEXT NOT NULL,
            source_origin TEXT,
            paper_id TEXT,
            known_adduct_parent_paper_id TEXT,
            canonical_mz REAL NOT NULL,
            paper_mz REAL,
            charge INTEGER,
            adduct TEXT,
            canonical_rt_dionex_min REAL NOT NULL,
            rt_bruker_min REAL,
            rt_qehf_min REAL,
            rt_agilent_min REAL,
            rt_agilent_source TEXT,
            rt_exploris_min REAL,
            rt_exploris_source TEXT,
            n_platforms_detected INTEGER,
            platforms_list TEXT,
            blank_evidence_tier TEXT,
            solvent_overlap_flag INTEGER,
            solvent_overlap_source TEXT,
            is_endogenous_lipid_mimic INTEGER,
            recommended_action TEXT,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER
        );
        CREATE TABLE spectra (
            spectrum_id TEXT PRIMARY KEY,
            feature_id TEXT NOT NULL REFERENCES features(feature_id),
            polarity TEXT NOT NULL,
            instrument TEXT NOT NULL,
            analyzer_type TEXT NOT NULL,
            acq_mode TEXT NOT NULL,
            collision_energy TEXT NOT NULL,
            precursor_mz REAL NOT NULL,
            obs_rt_min REAL,
            dionex_rt_min REAL,
            quality_tier TEXT NOT NULL,
            precursor_purity REAL,
            ms2_snr REAL,
            max_ms2_bp REAL,
            low_mass_cutoff_da REAL,
            precursor_int_frac REAL,
            precursor_iso_frac REAL,
            n_peaks INTEGER,
            n_non_prec_gt5pct INTEGER,
            source_spectrum_id TEXT,
            peaks_json TEXT NOT NULL,
            cross_plat_ms2_max_cos REAL,
            ms2_conflict_flag INTEGER,
            is_primary_representative INTEGER
        );
        CREATE TABLE quarantine_artifacts (
            artifact_id TEXT PRIMARY KEY,
            artifact_type TEXT NOT NULL,
            polarity TEXT,
            mz REAL,
            rt_dionex_min REAL,
            paper_id TEXT,
            name TEXT,
            adduct TEXT,
            reason TEXT,
            source TEXT
        );
        CREATE TABLE library_metadata (
            key TEXT PRIMARY KEY,
            value TEXT
        );
        CREATE INDEX idx_features_mz_rt ON features(polarity, canonical_mz, canonical_rt_dionex_min);
        CREATE INDEX idx_features_cmp ON features(compound_id);
        CREATE INDEX idx_spectra_feat ON spectra(feature_id, quality_tier);
        """
    )
    comp_df.to_sql("compounds", conn, if_exists="append", index=False)
    features_df.to_sql("features", conn, if_exists="append", index=False)
    spec_df.to_sql("spectra", conn, if_exists="append", index=False)
    quar_df.to_sql("quarantine_artifacts", conn, if_exists="append", index=False)

    meta_kv = [
        ("version", "LipidCAT_Eppendorf_v1.0"),
        ("build_timestamp_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
        ("n_compounds", str(len(comp_df))),
        ("n_features", str(len(features_df))),
        ("n_spectra", str(len(spec_df))),
        ("n_quarantine", str(len(quar_df))),
        ("n_splash_excluded", str(n_splash_caught)),
        ("n_ms2_conflicts_flagged", str(n_conflicts)),
    ]
    conn.executemany("INSERT INTO library_metadata(key, value) VALUES (?, ?)", meta_kv)
    conn.commit()
    # Verify foreign_key_check inside SQLite
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    conn.close()
    assert len(fk_err) == 0, f"SQLite FK violations: {fk_err[:5]}"
    print("SQLite written & PRAGMA foreign_key_check = 0 violations!", flush=True)

    # 8. Export Standard MSP & MGF Libraries
    feat_map = features_df.set_index("feature_id").to_dict("index")
    comp_map = comp_df.set_index("compound_id").to_dict("index")

    lib_counts = {}
    for pol, pol_full in [("Pos", "Positive"), ("Neg", "Negative")]:
        pspec = spec_df[spec_df["polarity"] == pol]
        # Core_AHigh: ONLY A_High spectra, excluding any ms2_conflict_flag=True
        core = pspec[(pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"])]
        ext = pspec[pspec["quality_tier"].isin(["A_High", "B1_Chimeric", "B2_LowFrag"])]

        n_core = write_standard_msp_and_mgf(
            core, feat_map, comp_map,
            os.path.join(LIBS_DIR, f"LipidCAT_Eppendorf_v1_{pol}_Core_AHigh.msp"),
            os.path.join(LIBS_DIR, f"LipidCAT_Eppendorf_v1_{pol}_Core_AHigh.mgf"),
            pol_full,
        )
        n_ext = write_standard_msp_and_mgf(
            ext, feat_map, comp_map,
            os.path.join(LIBS_DIR, f"LipidCAT_Eppendorf_v1_{pol}_Extended.msp"),
            os.path.join(LIBS_DIR, f"LipidCAT_Eppendorf_v1_{pol}_Extended.mgf"),
            pol_full,
        )
        lib_counts[f"{pol}_Core_AHigh"] = n_core
        lib_counts[f"{pol}_Extended"] = n_ext
        print(f"  Exported {pol}: Core_AHigh={n_core} (MSP+MGF), Extended={n_ext} (MSP+MGF)", flush=True)

    n_q_msp = write_quarantine_msp(
        quar_specs,
        os.path.join(LIBS_DIR, "LipidCAT_Eppendorf_v1_Quarantine_RingingArtifacts.msp"),
    )
    lib_counts["Quarantine_RingingArtifacts_MSP"] = n_q_msp
    print(f"  Exported Quarantine_RingingArtifacts.msp: {n_q_msp} spectra", flush=True)

    # Save build summary JSON
    build_summary = {
        "n_compounds": len(comp_df),
        "n_features": len(features_df),
        "n_features_pos": int((features_df["polarity"] == "Pos").sum()),
        "n_features_neg": int((features_df["polarity"] == "Neg").sum()),
        "confidence_tiers": features_df["confidence_tier"].value_counts().to_dict(),
        "n_spectra": len(spec_df),
        "spectra_tiers": spec_df["quality_tier"].value_counts().to_dict(),
        "spectra_by_instrument": spec_df.groupby(["polarity", "instrument", "collision_energy", "quality_tier"]).size().unstack(fill_value=0).reset_index().to_dict("records"),
        "n_quarantine": len(quar_df),
        "quarantine_by_type": quar_df["artifact_type"].value_counts().to_dict(),
        "n_splash_excluded": n_splash_caught,
        "n_endogenous_mimic_compounds": int(comp_df["is_endogenous_lipid_mimic"].sum()),
        "n_endogenous_mimic_features": int(features_df["is_endogenous_lipid_mimic"].sum()),
        "n_homologue_chains": int(comp_df[comp_df["homologue_series_id"] != ""]["homologue_series_id"].nunique()),
        "n_homologue_compounds": int((comp_df["homologue_series_id"] != "").sum()),
        "n_ms2_conflicts_flagged": n_conflicts,
        "library_exports": lib_counts,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(os.path.join(V1_ROOT, "build_summary_v1.json"), "w", encoding="utf-8") as f:
        json.dump(build_summary, f, indent=2)

    print(f"\nBuild complete in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
