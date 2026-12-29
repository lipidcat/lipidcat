import os
import re
import ast
import json
import math
import time
import sqlite3
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import interp1d

warnings.filterwarnings("ignore")

# ==============================================================================
# REPO-RELATIVE PATHS (100% REPRODUCIBLE FROM STAGE 1 + STAGE 2)
# ==============================================================================
REPO_ROOT = Path(__file__).resolve().parents[2]
EXPL_BRUKER = REPO_ROOT / "processed_data" / "exploration" / "01_bruker_eppendorf"
EXPL_MULTI = REPO_ROOT / "processed_data" / "exploration" / "02_multi_inst_eppendorf"
V1_STAGE2 = REPO_ROOT / "processed_data" / "lipid_cat_eppendorf_v1"
INPUTS_DIR = V1_STAGE2 / "inputs"
ANNOT_DIR = V1_STAGE2 / "annotations"

REF_DB_ROOT = REPO_ROOT / "ref_db"
TABLES_DIR = REF_DB_ROOT / "tables"
LIBS_DIR = REF_DB_ROOT / "libraries"
SQLITE_PATH = REF_DB_ROOT / "lipid_cat_v0.1.3.sqlite"

TABLES_DIR.mkdir(parents=True, exist_ok=True)
LIBS_DIR.mkdir(parents=True, exist_ok=True)

# Stage 1 upstream audited 4-platform inputs
AUDIT_DIR = EXPL_MULTI / "audit"
PAPER_RECALL_CSV = AUDIT_DIR / "paper_268_ubq_4platform_recall.csv"
NEW_POS_CSV = AUDIT_DIR / "newly_discovered_pos_ge3_platforms.csv"
NEW_NEG_CSV = AUDIT_DIR / "newly_discovered_neg_ge3_platforms.csv"

BR_MS1_PQ = EXPL_BRUKER / "step2_ms1" / "aligned_ms1_features.parquet"
BR_TGT40_PQ = EXPL_BRUKER / "step3_targeted_ms2" / "targeted_cid40_library.parquet"
BR_DDAP_PQ = EXPL_BRUKER / "step4_dda_ms2" / "dda_pos_e2027_library.parquet"
BR_DDAN_PQ = EXPL_BRUKER / "step4_dda_ms2" / "dda_neg_e2027_library.parquet"

QE_B = EXPL_MULTI / "qehf" / "stageB_full"
QE_P_MS1_PQ = QE_B / "qehf_pos_aligned_ms1.parquet"
QE_N_MS1_PQ = QE_B / "qehf_neg_aligned_ms1.parquet"
QE_P20_PQ = QE_B / "qehf_pos_shcd20_library.parquet"
QE_P40_PQ = QE_B / "qehf_pos_shcd40_library.parquet"
QE_N20_PQ = QE_B / "qehf_neg_shcd20_library.parquet"
QE_N40_PQ = QE_B / "qehf_neg_shcd40_library.parquet"

AG_DIR = EXPL_MULTI / "agilent"
AG_P_MS1_PQ = AG_DIR / "step2_ms1" / "agilent_pos_aligned_ms1.parquet"
AG_N_MS1_PQ = AG_DIR / "step2_ms1" / "agilent_neg_aligned_ms1.parquet"
AG_RT_JSON = AG_DIR / "step2_ms1" / "rt_mapping_agilent_vs_bruker.json"
AG_P40_PQ = AG_DIR / "step3_targeted_ms2" / "agilent_pos_targeted_cid40_library.parquet"
AG_N40_PQ = AG_DIR / "step3_targeted_ms2" / "agilent_neg_targeted_cid40_library.parquet"

EX_DIR = EXPL_MULTI / "exploris"
EX_P_MS1_PQ = EX_DIR / "step2_ms1" / "exploris_pos_aligned_ms1.parquet"
EX_N_MS1_PQ = EX_DIR / "step2_ms1" / "exploris_neg_aligned_ms1.parquet"
EX_P_MS2_PQ = EX_DIR / "step3_ms2" / "exploris_pos_master_targeted_shcd_library.parquet"
EX_N_MS2_PQ = EX_DIR / "step3_ms2" / "exploris_neg_e27_targeted_shcd_library.parquet"
EX_RT_CURVE_CSV = EX_DIR / "step4_cross_lc_compare" / "cross_lc_rt_mapping_curve.csv"

# Stage 2 deliverables
BR2023_PQ = INPUTS_DIR / "bruker_2023_cleaned_ms2.parquet"
SPLASH_CSV = INPUTS_DIR / "splash_standards_all_adducts.csv"
SOLVENT_CSV = INPUTS_DIR / "paper_solvent_contaminants_S1_S3.csv"

STRUCT_CSV = ANNOT_DIR / "paper_structures_enriched.csv"
CURATED_CMP_CSV = ANNOT_DIR / "paper_unique_compounds_33.csv"
KELLER_CSV = ANNOT_DIR / "keller2008_putative_matches.csv"
ADDUCT_LINKS_CSV = ANNOT_DIR / "new_features_known_adduct_links.csv"

VERSION = "v0.1.3"

# Atomic masses for exact curated adduct verification & FA salt-cluster linking
M_H = 1.00782503223
M_C = 12.0
M_N = 14.00307400443
M_O = 15.99491461957
M_Na = 22.9897692820
M_K = 38.9637064864
M_Cl = 34.968852682
E_MASS = 0.000548579909
M_NH4 = M_N + 4 * M_H
M_NH3 = M_N + 3 * M_H
M_H2O = 2 * M_H + M_O
M_ACN = 2 * M_C + 3 * M_H + M_N
M_MEOH = M_C + 4 * M_H + M_O
M_HCOOH = M_C + 2 * M_H + 2 * M_O
M_CH3COOH = 2 * M_C + 4 * M_H + 2 * M_O
M_C4H8 = 4 * M_C + 8 * M_H
M_NAHCOO = M_Na + M_C + M_H + 2 * M_O  # 67.987424 Da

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

# Known Paper 268 exact duplicate pairs (merge target -> dropped alias)
PAPER_EXACT_DUPS = {
    ("Pos", "P0007"): ("Pos", "P0001", 669.4404),  # Irgafos 168 [M+Na]+
    ("Neg", "P0156"): ("Neg", "P0151", 325.1841),  # C12-LAS [M-H]-
}

CONFIRMED_ANNOT_LEVELS = {
    "MS2_confirmed_Paper",
    "Known_adduct_or_TableS8_of_Paper",
    "Audit_v0.1.3_MS2_Confirmed",
    "Level1_Standard",
    "Level2a_MS2_Library",
}

TIER_RANK = {
    "A_High": 5,
    "B1_Chimeric": 4,
    "B2_LowFrag": 3,
    "B3_UnverifiedPurity_2023CSV": 2,
    "B4_OffRT": 2,
    "C_LowSignal": 1,
}

EXTENDED_TIERS = {"A_High", "B1_Chimeric", "B2_LowFrag", "B3_UnverifiedPurity_2023CSV", "B4_OffRT"}

ROLE_RANK = {
    "PRIMARY_MS2_CORE": 3,
    "PRIMARY_MS2_EXTENDED": 2,
    "CANDIDATE_MS1_POOL": 1,
}

CE_GROUPS = {
    "CE40": {"CID40", "sHCD35-40-45", "sHCD30-40-50"},
    "CE20": {"CID20", "sHCD15-20-25"},
    "CE60": {"CID60"},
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


def normalize_adduct_syntax(adduct_str):
    """Standardize adduct notation (MS-DIAL/GNPS-compatible formate syntax; strip daggers)."""
    a = clean_str(adduct_str).replace("ǂ", "").replace("‡", "")
    mapping = {
        "[M-H+HCOOH]-": "[M+FA-H]-",
        "[M+HCOO]-": "[M+FA-H]-",
        "[2M-H+HCOOH]-": "[2M+FA-H]-",
    }
    return mapping.get(a, a)


def adduct_charge(adduct_str):
    a = clean_str(adduct_str)
    if "2+" in a or "2-" in a:
        return 2
    return 1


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
    - Removes Exploris RF226 notch + sidebands [226.68, 226.92]
    - Caps strictly at m <= prec_mz + 2.0 Da
    - Normalizes base peak = 100.0 and filters rel >= min_rel (0.5%)
    - Greedy intensity-descending <20.5 mDa suppression (0 <20 mDa splits)
    - Sorts ascending by m/z
    """
    pts = parse_peaks_raw(peaks_raw)
    if not pts:
        return []
    arr = np.array(pts, dtype=np.float64)
    mask = (arr[:, 0] <= prec_mz + max_offset) & (arr[:, 1] > 0)
    if "Exploris" in instrument:
        mask &= ~((arr[:, 0] >= 226.68) & (arr[:, 0] <= 226.92))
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

    order = np.argsort(arr[:, 1])[::-1]
    kept = []
    for idx in order:
        m, inten = float(arr[idx, 0]), float(arr[idx, 1])
        if any(abs(m - km) < min_sep_da for km, _ in kept):
            continue
        kept.append((m, inten))

    kept.sort(key=lambda x: x[0])
    bp = max(x[1] for x in kept)
    return [[round(m, 5), round(i / bp * 100.0, 3)] for m, i in kept]


def count_forbidden_mass_defects(peaks, prec_mz):
    """Count non-precursor peaks <300 Da with chemically forbidden mass defect (frac 0.35-0.85, int >= 15%)."""
    cnt = 0
    for m, inten in peaks:
        if m < 300.0 and inten >= 15.0 and not (-0.5 <= (m - prec_mz) <= 2.5):
            frac = m - math.floor(m)
            if 0.35 <= frac <= 0.85:
                cnt += 1
    return cnt


def is_mobile_phase_59_dominated(peaks, prec_mz):
    """Detect mobile-phase [ACN+NH4]+ (m/z 59.0609) dominated spectra (>=50% TIC & <2 other >=5% non-prec peaks)."""
    if not peaks:
        return False
    tot = sum(i for _, i in peaks)
    if tot <= 0:
        return False
    i59 = sum(i for m, i in peaks if abs(m - 59.0609) <= 0.02)
    other_gt5 = sum(
        1 for m, i in peaks
        if abs(m - 59.0609) > 0.02 and not (-0.5 <= (m - prec_mz) <= 2.5) and i >= 5.0
    )
    return (i59 / tot) >= 0.50 and other_gt5 < 2


def has_single_peak_forbidden_defect(peaks, prec_mz):
    """Check if the sole non-precursor fragment has a forbidden mass defect (<300 Da, frac 0.35-0.85)."""
    non_prec = [(m, i) for m, i in peaks if not (-0.5 <= (m - prec_mz) <= 2.5) and i >= 5.0]
    if len(non_prec) != 1:
        return False
    m = non_prec[0][0]
    return m < 300.0 and (0.35 <= (m - math.floor(m)) <= 0.85)


def recompute_spectrum_metrics_and_tier(
    peaks, prec_mz, purity, snr, max_bp, orig_tier, inst, acq_mode="",
    missed_apex=False, abs_drt=0.0
):
    """
    Uniform mutually exclusive quality tiering for v0.1.3:
    C_LowSignal -> B2_LowFrag -> B1_Chimeric -> B3_UnverifiedPurity_2023CSV -> B4_OffRT -> A_High
    Note: 1-fragment (<2 non-prec >=5%) gating is finalized AFTER cross-platform verification so genuine
    cross-platform-verified 1-fragment spectra (e.g. FA multimers / sulfonates) survive while 1-peak noise drops.
    """
    if not peaks:
        return "D_NoMS2", np.nan, np.nan, np.nan, 0, 0, False
    arr = np.array(peaks, dtype=np.float64)
    mzs, ints = arr[:, 0], arr[:, 1]
    tot = float(ints.sum())
    low_cut = float(mzs.min())
    prec_strict = float(ints[np.abs(mzs - prec_mz) <= 0.5].sum() / tot) if tot > 0 else 1.0
    prec_iso = float(ints[(mzs >= prec_mz - 0.5) & (mzs <= prec_mz + 2.5)].sum() / tot) if tot > 0 else 1.0
    non_prec_gt5 = int(np.sum(((mzs < prec_mz - 0.5) | (mzs > prec_mz + 2.5)) & (ints >= 5.0)))

    n_forb = count_forbidden_mass_defects(peaks, prec_mz)
    mp59_dom = is_mobile_phase_59_dominated(peaks, prec_mz)
    low_frag = bool((tot > 0 and prec_iso >= 0.80 and non_prec_gt5 <= 1) or mp59_dom or non_prec_gt5 == 0)
    chimeric = bool(pd.notna(purity) and float(purity) < 0.70)

    is_low_sig = (orig_tier == "C_LowSignal") or bool(missed_apex) or (n_forb >= 3)
    if not is_low_sig and pd.notna(snr) and float(snr) < 5.0:
        is_low_sig = True
    if not is_low_sig and inst == "Bruker_maXisII" and acq_mode != "Targeted_CID_2023CSV" and pd.notna(max_bp):
        if float(max_bp) < 300.0:
            is_low_sig = True

    needs_xplat_1frag_verify = False
    if is_low_sig:
        tier = "C_LowSignal"
    elif low_frag:
        tier = "B2_LowFrag"
    elif chimeric:
        tier = "B1_Chimeric"
    elif acq_mode == "Targeted_CID_2023CSV" or pd.isna(purity):
        # USER POLICY A2: 0 unverified-purity 2023 Bruker CSV spectra in Core_AHigh!
        tier = "B3_UnverifiedPurity_2023CSV"
    elif abs_drt > 0.40:
        tier = "B4_OffRT"
    else:
        if non_prec_gt5 < 2:
            if has_single_peak_forbidden_defect(peaks, prec_mz):
                tier = "C_LowSignal"
            else:
                tier = "A_High"
                needs_xplat_1frag_verify = True
        else:
            tier = "A_High"

    return tier, round(low_cut, 4), round(prec_strict, 4), round(prec_iso, 4), len(peaks), non_prec_gt5, needs_xplat_1frag_verify


def cosine_noprec(p1, p2, prec_mz, min_mz=85.0, tol=0.02):
    """NoPrec Cosine similarity with configurable low-mass cutoff (returns (cos, n_a, n_b))."""
    def prep(pts):
        if not pts:
            return np.zeros((0, 2), dtype=np.float64)
        a = np.array(pts, dtype=np.float64)
        d = a[:, 0] - prec_mz
        m = (a[:, 0] >= min_mz) & ((d < -0.5) | (d > 2.5))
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


def build_curated_adduct_table(neutral_mass, chem_class, is_perm_cat, formula, ckey):
    """
    Build exact theoretical adduct list for a curated compound so EVERY feature in a curated
    compound cluster has a mathematically exact adduct label (0 errors > 10 ppm!).
    """
    if is_perm_cat:
        return [
            ("Pos", "[M]+", neutral_mass - E_MASS, 1),
            ("Pos", "[2M-H]+", 2 * neutral_mass - M_H - E_MASS, 1),
        ]
    if ckey == "CMP_37":
        return [("Pos", "[M+H]+", neutral_mass + M_H - E_MASS, 1)]

    pos_list = [
        ("Pos", "[M+H]+", neutral_mass + M_H - E_MASS, 1),
        ("Pos", "[M+NH4]+", neutral_mass + M_NH4 - E_MASS, 1),
        ("Pos", "[M+Na]+", neutral_mass + M_Na - E_MASS, 1),
        ("Pos", "[M+K]+", neutral_mass + M_K - E_MASS, 1),
        ("Pos", "[M+2Na-H]+", neutral_mass + 2 * M_Na - M_H - E_MASS, 1),
        ("Pos", "[M-H2O+H]+", neutral_mass - M_H2O + M_H - E_MASS, 1),
        ("Pos", "[M-2H2O+H]+", neutral_mass - 2 * M_H2O + M_H - E_MASS, 1),
        ("Pos", "[M+ACN+H]+", neutral_mass + M_ACN + M_H - E_MASS, 1),
        ("Pos", "[M+ACN+NH4]+", neutral_mass + M_ACN + M_NH4 - E_MASS, 1),
        ("Pos", "[M+ACN+Na]+", neutral_mass + M_ACN + M_Na - E_MASS, 1),
        ("Pos", "[M+CH3OH+H]+", neutral_mass + M_MEOH + M_H - E_MASS, 1),
        ("Pos", "[2M+H]+", 2 * neutral_mass + M_H - E_MASS, 1),
        ("Pos", "[2M+NH4]+", 2 * neutral_mass + M_NH4 - E_MASS, 1),
        ("Pos", "[2M+Na]+", 2 * neutral_mass + M_Na - E_MASS, 1),
        ("Pos", "[2M+K]+", 2 * neutral_mass + M_K - E_MASS, 1),
        ("Pos", "[2M+ACN+NH4]+", 2 * neutral_mass + M_ACN + M_NH4 - E_MASS, 1),
        ("Pos", "[2M+H+ACN+NH4]2+", (2 * neutral_mass + M_H + M_ACN + M_NH4 - 2 * E_MASS) / 2.0, 2),
        ("Pos", "[M+2H]2+", (neutral_mass + 2 * M_H - 2 * E_MASS) / 2.0, 2),
        ("Pos", "[M+H+NH4]2+", (neutral_mass + M_H + M_NH4 - 2 * E_MASS) / 2.0, 2),
        ("Pos", "[M+2Na]2+", (neutral_mass + 2 * M_Na - 2 * E_MASS) / 2.0, 2),
    ]
    if "N" in formula:
        pos_list.append(("Pos", "[M-NH3+H]+", neutral_mass - M_NH3 + M_H - E_MASS, 1))
        pos_list.append(("Pos", "[M-NH3-H2O+H]+", neutral_mass - M_NH3 - M_H2O + M_H - E_MASS, 1))
    if chem_class == "plastic_stabilizer":
        pos_list.append(("Pos", "[M-C4H8+H]+", neutral_mass - M_C4H8 + M_H - E_MASS, 1))

    if chem_class in ("polymer_PEG", "polymer_PPG"):
        return pos_list

    neg_list = [
        ("Neg", "[M-H]-", neutral_mass - M_H + E_MASS, 1),
        ("Neg", "[M+FA-H]-", neutral_mass + M_HCOOH - M_H + E_MASS, 1),
        ("Neg", "[M+CH3COO]-", neutral_mass + M_CH3COOH - M_H + E_MASS, 1),
        ("Neg", "[M+Cl]-", neutral_mass + M_Cl + E_MASS, 1),
        ("Neg", "[M+Na-2H]-", neutral_mass + M_Na - 2 * M_H + E_MASS, 1),
        ("Neg", "[M+K-2H]-", neutral_mass + M_K - 2 * M_H + E_MASS, 1),
        ("Neg", "[M+Na+Cl-2H]-", neutral_mass + M_Na + M_Cl - 2 * M_H + E_MASS, 1),
        ("Neg", "[M-H2O-H]-", neutral_mass - M_H2O - M_H + E_MASS, 1),
        ("Neg", "[2M-H]-", 2 * neutral_mass - M_H + E_MASS, 1),
        ("Neg", "[2M+Na-2H]-", 2 * neutral_mass + M_Na - 2 * M_H + E_MASS, 1),
        ("Neg", "[2M+FA-H]-", 2 * neutral_mass + M_HCOOH - M_H + E_MASS, 1),
        ("Neg", "[M-2H]2-", (neutral_mass - 2 * M_H + 2 * E_MASS) / 2.0, 2),
    ]
    # Exact fatty acid sodium-formate & sodiated multimer clusters: [kM + (k-1)Na + n*NaHCOO - kH]-
    if chem_class == "fatty_acid_FA":
        for k in range(1, 6):
            for n_sf in range(0, 6):
                if k == 1 and n_sf == 0:
                    continue
                if k == 2 and n_sf == 0:
                    continue  # already added [2M+Na-2H]-
                mz_cl = k * neutral_mass + (k - 1) * M_Na + n_sf * M_NAHCOO - k * M_H + E_MASS
                if 100.0 <= mz_cl <= 1600.0:
                    parts = [f"{k}M" if k > 1 else "M"]
                    if k > 1:
                        parts.append(f"+{k-1}Na" if k > 2 else "+Na")
                    if n_sf > 0:
                        parts.append(f"+{n_sf}NaHCOO" if n_sf > 1 else "+NaHCOO")
                    parts.append(f"-{k}H" if k > 1 else "-H")
                    aname = "[" + "".join(parts) + "]-"
                    neg_list.append(("Neg", aname, mz_cl, 1))
    return pos_list + neg_list


# ==============================================================================
# RT MAPPERS (BOUNDED / CLAMPED EXTRAPOLATION — 0 NEGATIVE RTs)
# ==============================================================================
class CrossLCRTMappers:
    def __init__(self):
        ag_rt = json.load(open(AG_RT_JSON, encoding="utf-8"))
        self.br_to_ag = interp1d(ag_rt["knots_bruker_rt"], ag_rt["knots_agilent_rt"], bounds_error=False, fill_value="extrapolate")
        self.ag_to_br = interp1d(ag_rt["knots_agilent_rt"], ag_rt["knots_bruker_rt"], bounds_error=False, fill_value="extrapolate")

        ex_df = pd.read_csv(EX_RT_CURVE_CSV)
        self.ex_br_min = float(ex_df["bruker_rt_min"].min())
        self.ex_br_max = float(ex_df["bruker_rt_min"].max())
        self.br_to_ex_pos = interp1d(ex_df["bruker_rt_min"].values, ex_df["pred_exploris_pos_rt_min"].values, bounds_error=False, fill_value="extrapolate")
        self.ex_pos_to_br = interp1d(ex_df["pred_exploris_pos_rt_min"].values, ex_df["bruker_rt_min"].values, bounds_error=False, fill_value="extrapolate")
        self.br_to_ex_neg = interp1d(ex_df["bruker_rt_min"].values, ex_df["pred_exploris_neg_rt_min"].values, bounds_error=False, fill_value="extrapolate")
        self.ex_neg_to_br = interp1d(ex_df["pred_exploris_neg_rt_min"].values, ex_df["bruker_rt_min"].values, bounds_error=False, fill_value="extrapolate")

    def pred_agilent(self, br_rt):
        val = float(self.br_to_ag(br_rt))
        if not np.isfinite(val) or val < 0.0:
            return np.nan
        return round(val, 3)

    def pred_exploris(self, br_rt, pol):
        fn = self.br_to_ex_pos if pol == "Pos" else self.br_to_ex_neg
        val = float(fn(br_rt))
        if not np.isfinite(val) or val < 0.0:
            return np.nan
        return round(val, 3)

    def to_dionex(self, rt, inst, pol):
        if inst in ("Bruker_maXisII", "Thermo_QExactive_HF"):
            return float(rt)
        if inst == "Agilent_6546_QTOF":
            return float(self.ag_to_br(rt))
        if inst == "Thermo_Exploris240":
            return float(self.ex_pos_to_br(rt)) if pol == "Pos" else float(self.ex_neg_to_br(rt))
        return float(rt)


# ==============================================================================
# SPLASH & SOLVENT MATCHERS (EXPANDED M+0 / M+1 / M+2 / IN-SOURCE)
# ==============================================================================
PRIMARY_M0_SPLASH_ADDUCTS = {
    "[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+", "[M-H2O+H]+",
    "[2M+H]+", "[2M+NH4]+", "[2M+Na]+",
    "[M-H]-", "[M+HCOO]-", "[M-CH3]-", "[2M-H]-", "[M+Cl]-", "[M+CH3COO]-",
}


def check_splash_feature(mz, rt_dionex, pol, splash_df, is_paper=False, has_qehf=True):
    """
    RT-aware & isotopologue-aware SPLASH screen:
    - M0 primary adducts: <=15 ppm & |dRT| <= 1.0 min (for all features).
    - M+1 / M+2 13C isotopologues, [M+ACN+*]+, InSource fragments: <=15 ppm & |dRT| <= 0.65 min
      ONLY on non-Paper features lacking QE HF detection (QE HF samples were not SPLASH-spiked).
    """
    sub = splash_df[splash_df["polarity"] == pol]
    if len(sub) == 0:
        return None
    mzs = sub["theoretical_mz"].astype(float).values
    ppm = np.abs(mzs - mz) / mz * 1e6
    cand = np.where(ppm <= 15.0)[0]
    for idx in cand:
        r = sub.iloc[idx]
        iso_t = clean_str(r.get("isotopologue_type", "M0")) or "M0"
        add = clean_str(r["adduct"])
        drt = abs(float(r["avg_rt_dionex_min"]) - rt_dionex)
        if iso_t == "M0" and add in PRIMARY_M0_SPLASH_ADDUCTS:
            if drt <= 1.0:
                return {
                    "splash_name": clean_str(r["standard_name"]),
                    "splash_adduct": add,
                    "isotopologue_type": iso_t,
                    "splash_mz": float(r["theoretical_mz"]),
                    "err_ppm": round(float((mz - float(r["theoretical_mz"])) / float(r["theoretical_mz"]) * 1e6), 2),
                }
        else:
            if (not is_paper) and (not has_qehf) and drt <= 0.65:
                return {
                    "splash_name": clean_str(r["standard_name"]),
                    "splash_adduct": add,
                    "isotopologue_type": iso_t,
                    "splash_mz": float(r["theoretical_mz"]),
                    "err_ppm": round(float((mz - float(r["theoretical_mz"])) / float(r["theoretical_mz"]) * 1e6), 2),
                }
    return None


def check_splash_spectrum(pmz, rt_dionex, pol, splash_df, inst, acq_mode):
    """
    Spectrum-level SPLASH guard (catches Bruker DDA M0/M+1/M+2/in-source SPLASH scans
    like TG 15:0-18:1(d7)-15:0 [M+Na]+ M+1 at 835.75 @ 21.125 min!).
    """
    sub = splash_df[splash_df["polarity"] == pol]
    if len(sub) == 0:
        return None
    mzs = sub["theoretical_mz"].astype(float).values
    ppm = np.abs(mzs - pmz) / pmz * 1e6
    cand = np.where(ppm <= 15.0)[0]
    for idx in cand:
        r = sub.iloc[idx]
        iso_t = clean_str(r.get("isotopologue_type", "M0")) or "M0"
        add = clean_str(r["adduct"])
        drt = abs(float(r["avg_rt_dionex_min"]) - rt_dionex)
        if iso_t == "M0" and add in PRIMARY_M0_SPLASH_ADDUCTS and drt <= 0.80:
            return {
                "splash_name": clean_str(r["standard_name"]),
                "splash_adduct": add,
                "isotopologue_type": iso_t,
                "err_ppm": round(float((pmz - float(r["theoretical_mz"])) / float(r["theoretical_mz"]) * 1e6), 2),
            }
        # Bruker DDA E2027/E27n30 runs can acquire M+1/M+2/in-source of spiked SPLASH
        if inst == "Bruker_maXisII" and acq_mode == "DDA_CID" and drt <= 0.50:
            return {
                "splash_name": clean_str(r["standard_name"]),
                "splash_adduct": add,
                "isotopologue_type": iso_t,
                "err_ppm": round(float((pmz - float(r["theoretical_mz"])) / float(r["theoretical_mz"]) * 1e6), 2),
            }
    return None


def check_solvent_match(mz, rt_dionex, pol, solv_df):
    sub = solv_df[solv_df["polarity"] == pol]
    if len(sub) == 0:
        return None
    mzs = sub["mz"].astype(float).values
    ppm = np.abs(mzs - mz) / mz * 1e6
    cand = np.where(ppm <= 15.0)[0]
    for idx in cand:
        r = sub.iloc[idx]
        if abs(float(r["rt_min"]) - rt_dionex) <= 0.6:
            return {
                "solvent_name": f"{clean_str(r['solvent'])}_{clean_str(r['source_table'])}",
                "solvent_source": clean_str(r["source_table"]),
                "solvent_mz": float(r["mz"]),
            }
    return None


# ==============================================================================
# FEATURE DEDUPLICATION & COMPOUND GROUPING
# ==============================================================================
def deduplicate_features(features_df):
    """
    General within-polarity deduplication pass (<=10 ppm & <=0.15 min on canonical_mz & canonical_rt).
    Preserves full provenance (merged paper_ids, source_fids, union of platforms_list, best observed RTs).
    """
    features_df = features_df.reset_index(drop=True)
    # Sort priority: Paper_268_UBQ > Paper_TableS22 > Newly_Discovered; higher n_platforms_detected first
    src_rank = {"Paper_268_UBQ": 0, "Paper_TableS22_EndogenousMimic": 1}
    order = sorted(
        range(len(features_df)),
        key=lambda i: (
            src_rank.get(features_df.at[i, "source_origin"], 2),
            -int(features_df.at[i, "n_platforms_detected"]),
            clean_str(features_df.at[i, "paper_id"]) or "ZZZZ",
            i,
        ),
    )

    kept_idxs = []
    merged_log = []

    for i in order:
        pol_i = features_df.at[i, "polarity"]
        mz_i = float(features_df.at[i, "canonical_mz"])
        rt_i = float(features_df.at[i, "canonical_rt_dionex_min"])
        pid_i = clean_str(features_df.at[i, "paper_id"])

        match_k = None
        for k in kept_idxs:
            if features_df.at[k, "polarity"] != pol_i:
                continue
            mz_k = float(features_df.at[k, "canonical_mz"])
            rt_k = float(features_df.at[k, "canonical_rt_dionex_min"])
            ppm = abs(mz_i - mz_k) / mz_k * 1e6
            drt = abs(rt_i - rt_k)
            if ppm <= 10.0 and drt <= 0.15:
                match_k = k
                break

        if match_k is None:
            kept_idxs.append(i)
        else:
            # Merge metadata of i into match_k
            k = match_k
            if pid_i:
                cur_pids = [x for x in clean_str(features_df.at[k, "paper_id"]).split(";") if x]
                for p in pid_i.split(";"):
                    if p and p not in cur_pids:
                        cur_pids.append(p)
                features_df.at[k, "paper_id"] = ";".join(cur_pids)

            sf_i = clean_str(features_df.at[i, "_source_fid"])
            if sf_i:
                cur_sfs = [x for x in clean_str(features_df.at[k, "_source_fid"]).split(";") if x]
                for sf in sf_i.split(";"):
                    if sf and sf not in cur_sfs:
                        cur_sfs.append(sf)
                features_df.at[k, "_source_fid"] = ";".join(cur_sfs)

            # Union platforms_list
            p_union = []
            for p in (clean_str(features_df.at[k, "platforms_list"]).split(";") + clean_str(features_df.at[i, "platforms_list"]).split(";")):
                if p and p not in p_union:
                    p_union.append(p)
            features_df.at[k, "platforms_list"] = ";".join(p_union)
            features_df.at[k, "n_platforms_detected"] = len(p_union)

            # Fill missing observed RTs
            for rt_col in ("rt_bruker_min", "rt_qehf_min"):
                if pd.isna(features_df.at[k, rt_col]) and pd.notna(features_df.at[i, rt_col]):
                    features_df.at[k, rt_col] = features_df.at[i, rt_col]
            for rt_col, src_col in [("rt_agilent_min", "rt_agilent_source"), ("rt_exploris_min", "rt_exploris_source")]:
                if features_df.at[k, src_col] != "observed" and features_df.at[i, src_col] == "observed":
                    features_df.at[k, rt_col] = features_df.at[i, rt_col]
                    features_df.at[k, src_col] = "observed"

            if bool(features_df.at[i, "solvent_overlap_flag"]) and not bool(features_df.at[k, "solvent_overlap_flag"]):
                features_df.at[k, "solvent_overlap_flag"] = True
                features_df.at[k, "solvent_overlap_source"] = features_df.at[i, "solvent_overlap_source"]

            merged_log.append({
                "dropped_orig_fid": features_df.at[i, "feature_id"],
                "kept_orig_fid": features_df.at[k, "feature_id"],
                "polarity": pol_i,
                "dropped_mz": mz_i,
                "kept_mz": float(features_df.at[k, "canonical_mz"]),
                "ppm": round(abs(mz_i - float(features_df.at[k, "canonical_mz"])) / float(features_df.at[k, "canonical_mz"]) * 1e6, 2),
                "drt": round(abs(rt_i - float(features_df.at[k, "canonical_rt_dionex_min"])), 3),
                "dropped_paper_id": pid_i,
                "kept_paper_id": clean_str(features_df.at[k, "paper_id"]),
            })

    # Preserve original ordering of kept rows and re-number feature_ids cleanly?
    # Keep deterministic original ordering of kept rows!
    kept_set = set(kept_idxs)
    out = features_df.loc[[idx for idx in range(len(features_df)) if idx in kept_set]].copy().reset_index(drop=True)
    return out, merged_log


def build_compounds_and_homologues(features_df, curated_cmp_df, struct_df, adduct_links_df, keller_df):
    """
    Group ion-level features into neutral compounds (LCAT_E_CMP_0001..):
    1) Curated compounds (CMP_01..CMP_37): exact paper_id, exact source_fid adduct_links_df join,
       AND exact theoretical adduct/salt-cluster matching (<=8 ppm & |dRT|<=0.40 min) — includes
       all FA sodium-formate & sodiated multimer clusters!
    2) Shared paper_id (strictly checked against cluster-level conflicts)
    3) Unannotated co-eluting adducts/dimers/losses (|dRT|<=0.12 min, cluster span <=0.15 min,
       cluster-level paper_id & compound_key collision guards — ZERO bridge-union merges!)
    4) Exact adduct verification (0 curated features >10 ppm; unannotated secondary co-eluting features -> [M+?]+/[M-?]-)
    5) Keller 2008 MS1-only hits -> auxiliary `keller2008_putative_note` ONLY (NEVER formula/name!)
    6) Strict smooth >=3-member monotonic-RT homologue chains (dm<=0.005 Da, 0.02<=dRT<=1.5m, step ratio <=6x)
    """
    n = len(features_df)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def cluster_members(r):
        return [i for i in range(n) if find(i) == r]

    # Build curated compound lookup & comprehensive exact theoretical adduct tables
    curated_by_ckey = {}
    pid_to_ckey = {}
    curated_adduct_tables = {}
    for _, cr in curated_cmp_df.iterrows():
        ck = clean_str(cr["compound_key"])
        rec = cr.to_dict()
        curated_by_ckey[ck] = rec
        for pid in clean_str(rec.get("paper_ids", "")).split(";"):
            if pid:
                pid_to_ckey[pid] = ck
        curated_adduct_tables[ck] = build_curated_adduct_table(
            float(rec["exact_neutral_mass"]),
            clean_str(rec["chemical_class"]),
            bool(rec["is_perm_cat"]),
            clean_str(rec["neutral_formula"]),
            ck,
        )
    # Also include any additional paper_ids from struct_df (e.g., S22_FA22_1, AUDIT_*)
    for _, sr in struct_df.iterrows():
        ck = clean_str(sr["compound_key"])
        pid = clean_str(sr["paper_id"])
        if pid and ck and ck in curated_by_ckey:
            pid_to_ckey[pid] = ck
    # Alias P0007 -> CMP_01, P0156 -> CMP_08
    pid_to_ckey["P0007"] = "CMP_01"
    pid_to_ckey["P0156"] = "CMP_08"

    feat_ckey = {}
    feat_exact_adduct = {}

    # 1a. Map via paper_id
    for i in range(n):
        pids = [x for x in clean_str(features_df.at[i, "paper_id"]).split(";") if x]
        for pid in pids:
            if pid in pid_to_ckey:
                feat_ckey[i] = pid_to_ckey[pid]
                break

    # 1b. Map via EXACT source_fid join on adduct_links_df (ZERO wide 20 ppm re-matching!)
    if len(adduct_links_df) > 0:
        link_map = {}
        for _, lr in adduct_links_df.iterrows():
            key = (clean_str(lr["polarity"]), clean_str(lr["new_feature_id"]))
            link_map[key] = lr.to_dict()
        for i in range(n):
            pol = features_df.at[i, "polarity"]
            sfs = [x for x in clean_str(features_df.at[i, "_source_fid"]).split(";") if x]
            for sf in sfs:
                if (pol, sf) in link_map:
                    lr = link_map[(pol, sf)]
                    lck = clean_str(lr["parent_compound_key"])
                    ladd = normalize_adduct_syntax(lr.get("proposed_adduct", ""))
                    lpid = clean_str(lr.get("parent_paper_ids", ""))
                    if lck and i not in feat_ckey:
                        feat_ckey[i] = lck
                    if ladd:
                        feat_exact_adduct[i] = ladd
                    if lpid:
                        features_df.at[i, "known_adduct_parent_paper_id"] = lpid
                    break

    # 1c. Exact theoretical adduct & FA salt-cluster matching to all 37 curated compounds (<=8 ppm & |dRT|<=0.40 min)!
    # Compute reference RT per curated compound from already-mapped anchor features (fallback to catalog default_rt)
    ckey_anchor_rt = {}
    for ck, rec in curated_by_ckey.items():
        anc_rts = [float(features_df.at[i, "canonical_rt_dionex_min"]) for i, c in feat_ckey.items() if c == ck]
        ckey_anchor_rt[ck] = float(np.median(anc_rts)) if anc_rts else float(rec["default_rt"])

    for i in range(n):
        if i in feat_ckey:
            continue
        pol = features_df.at[i, "polarity"]
        fmz = float(features_df.at[i, "canonical_mz"])
        frt = float(features_df.at[i, "canonical_rt_dionex_min"])
        fpid = clean_str(features_df.at[i, "paper_id"])

        best_hit = None  # (abs_ppm, abs_drt, ck, aname, chg)
        for ck, rec in curated_by_ckey.items():
            crt = ckey_anchor_rt[ck]
            drt = abs(frt - crt)
            # Tighter RT window for general adducts, slightly wider 0.40 min for FA salt clusters & isomer doublets
            max_drt = 0.40 if rec["chemical_class"] in ("fatty_acid_FA", "monoacylglycerol_MG", "primary_fatty_amide_NAH") else 0.25
            if drt > max_drt:
                continue
            for apol, aname, tmz, chg in curated_adduct_tables[ck]:
                if apol != pol:
                    continue
                ppm = abs(fmz - tmz) / tmz * 1e6
                if ppm <= 8.0:
                    # Only pull a distinct Paper ID into a curated compound if it's a verified known adduct
                    # (e.g., FA NaHCOO/multimer cluster, Alcanox P0005/P0016, Irgafos/Erucamide/etc.)
                    # Skip pulling an unrelated Paper ID via obscure multi-salt adducts on non-FAs
                    if fpid and rec["chemical_class"] != "fatty_acid_FA":
                        # Allow Alcanox P0005/P0016 & standard adducts ([M+H/NH4/Na/K/2M+...]) within 0.15 min
                        if drt > 0.15:
                            continue
                    cand_tuple = (ppm, drt, ck, aname, chg)
                    if best_hit is None or cand_tuple < best_hit:
                        best_hit = cand_tuple
        if best_hit is not None:
            _, _, ck, aname, chg = best_hit
            feat_ckey[i] = ck
            feat_exact_adduct[i] = aname
            features_df.at[i, "known_adduct_parent_paper_id"] = clean_str(curated_by_ckey[ck].get("paper_ids", ""))

    # 1d. Verify & set EXACT adduct and charge on EVERY feature mapped to a curated compound!
    for i, ck in list(feat_ckey.items()):
        pol = features_df.at[i, "polarity"]
        fmz = float(features_df.at[i, "canonical_mz"])
        best_a = None
        for apol, aname, tmz, chg in curated_adduct_tables[ck]:
            if apol != pol:
                continue
            ppm = abs(fmz - tmz) / tmz * 1e6
            if best_a is None or ppm < best_a[0]:
                best_a = (ppm, aname, chg)
        if best_a is not None and best_a[0] <= 10.0:
            features_df.at[i, "adduct"] = normalize_adduct_syntax(best_a[1])
            features_df.at[i, "charge"] = int(best_a[2])
        else:
            # Should not happen unless an unrelated ion was mapped; unlink if >10 ppm from ALL theoretical adducts!
            del feat_ckey[i]

    def union(a, b, max_rt_span=0.15, allow_diff_pids=False, allow_curated_merge=False):
        ra, rb = find(a), find(b)
        if ra == rb:
            return False
        ma, mb = cluster_members(ra), cluster_members(rb)

        # Cluster-level compound_key collision guard (fixes bridge-union bug!)
        cks_a = {feat_ckey[x] for x in ma if x in feat_ckey}
        cks_b = {feat_ckey[x] for x in mb if x in feat_ckey}
        if cks_a and cks_b and cks_a != cks_b:
            return False
        if (not allow_curated_merge) and (bool(cks_a) != bool(cks_b)):
            # NEVER allow unannotated Step 3 mass diffs to hijack a curated compound cluster!
            return False

        # Cluster-level paper_id collision guard (fixes P0013+P0085 bridge-union bug!)
        if not allow_diff_pids:
            pids_a = {p for x in ma for p in clean_str(features_df.at[x, "paper_id"]).split(";") if p}
            pids_b = {p for x in mb for p in clean_str(features_df.at[x, "paper_id"]).split(";") if p}
            if pids_a and pids_b and pids_a.isdisjoint(pids_b):
                return False

        if max_rt_span is not None:
            rts = [float(features_df.at[x, "canonical_rt_dionex_min"]) for x in (ma + mb)]
            if max(rts) - min(rts) > max_rt_span:
                return False

        if ra < rb:
            parent[rb] = ra
        else:
            parent[ra] = rb
        return True

    # Union 1: Features sharing same curated compound_key
    # Note: for MG 18:0 (sn-1/sn-2 doublet at 6.79 & 7.02m) and NAH 18:0 (6.54 & 6.78m),
    # use tighter RT span 0.18m for isomers vs 0.45m for FAs/Paper compounds so distinct chromatographic
    # isomer peaks remain distinct compounds while BOTH inherit WARN_QUANT_INTERFERENCE!
    ckey_groups = {}
    for i, ck in feat_ckey.items():
        ckey_groups.setdefault(ck, []).append(i)
    for ck, idxs in ckey_groups.items():
        chem_cls = clean_str(curated_by_ckey[ck]["chemical_class"])
        span = 0.18 if ck in ("CMP_34", "CMP_35") else (0.50 if chem_cls == "fatty_acid_FA" else 0.60)
        idxs_sorted = sorted(idxs, key=lambda x: float(features_df.at[x, "canonical_rt_dionex_min"]))
        for a_i in range(len(idxs_sorted)):
            for b_i in range(a_i + 1, len(idxs_sorted)):
                union(idxs_sorted[a_i], idxs_sorted[b_i], max_rt_span=span, allow_diff_pids=True, allow_curated_merge=True)

    # Union 2: Features sharing same non-empty paper_id
    pid_to_first = {}
    for i in range(n):
        for pid in [x for x in clean_str(features_df.at[i, "paper_id"]).split(";") if x]:
            if pid in pid_to_first:
                union(pid_to_first[pid], i, max_rt_span=0.50, allow_diff_pids=False, allow_curated_merge=True)
            else:
                pid_to_first[pid] = i

    # Union 3: Unannotated co-eluting adducts / dimers / in-source losses within same polarity
    # Strictly forbidden from merging into curated compound clusters or bridging distinct paper_ids!
    POS_DIFFS = [
        ("+Na_vs_+NH4", 4.95539),
        ("+K_vs_+Na", 15.97394),
        ("+NH4_vs_+H", 17.02655),
        ("-H2O_vs_+H", 18.01056),
        ("+Na_vs_+H", 21.98194),
        ("+NH4_vs_-H2O+H", 35.03711),
        ("+K_vs_+H", 37.95588),
        ("+Na_vs_-H2O+H", 39.99250),
        ("+ACN+H_vs_+H", 41.02655),
        ("+ACN+NH4_vs_+H", 58.05310),
    ]
    NEG_DIFFS = [
        ("-H2O_vs_-H", 18.01056),
        ("+Na-2H_vs_-H", 21.98194),
        ("+Cl_vs_-H", 35.97668),
        ("+FA-H_vs_-H", 46.00548),
        ("+NaHCOO", M_NAHCOO),
    ]
    for pol in ("Pos", "Neg"):
        sub_idxs = [i for i in features_df.index[features_df["polarity"] == pol].tolist() if i not in feat_ckey]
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
                lo_m, hi_m = (mi, mj) if mi < mj else (mj, mi)
                dm = hi_m - lo_m
                tol = max(0.004, hi_m * 8e-6)
                matched = False
                for _, delta in diffs:
                    if abs(dm - delta) <= tol:
                        matched = True
                        break
                if not matched:
                    if pol == "Pos":
                        if (
                            abs(hi_m - (2 * lo_m - 1.00728)) <= tol
                            or abs(hi_m - (2 * lo_m + 16.01927)) <= tol
                            or abs(hi_m - (2 * lo_m + 20.97467)) <= tol
                        ):
                            matched = True
                    else:
                        if (
                            abs(hi_m - (2 * lo_m + 1.00728)) <= tol
                            or abs(hi_m - (2 * lo_m + 22.98922)) <= tol
                        ):
                            matched = True
                if matched:
                    union(i, j, max_rt_span=0.15, allow_diff_pids=False, allow_curated_merge=False)

    # Normalize all feature adducts & eliminate adduct hallucination on unannotated multi-feature clusters!
    clusters = {}
    for i in range(n):
        clusters.setdefault(find(i), []).append(i)
        features_df.at[i, "adduct"] = normalize_adduct_syntax(features_df.at[i, "adduct"])
        features_df.at[i, "charge"] = adduct_charge(features_df.at[i, "adduct"])

    for root, members in clusters.items():
        if any(i in feat_ckey for i in members):
            continue  # Curated compound features already have exact theoretical adducts!
        for pol in ("Pos", "Neg"):
            pmem = [i for i in members if features_df.at[i, "polarity"] == pol]
            if len(pmem) < 2:
                continue
            # If multiple unannotated features >1 Da apart share the same default adduct ([M+H]+ / [M-H]-),
            # never hallucinate [M+H]+/[M-H]- across distinct ions: keep Paper-annotated adduct if unique,
            # else mark unverified secondary features as [M+?]+ / [M-?]-!
            default_add = "[M+H]+" if pol == "Pos" else "[M-H]-"
            unk_add = "[M+?]+" if pol == "Pos" else "[M-?]-"
            same_def = [i for i in pmem if features_df.at[i, "adduct"] == default_add]
            if len(same_def) >= 2:
                # Keep at most 1 anchor (preferring Paper UBQ, else lowest m/z) ONLY if no ambiguity,
                # or mark secondary ions (>1 Da from anchor) as [M+?]+ / [M-?]-!
                same_def_sorted = sorted(
                    same_def,
                    key=lambda x: (0 if clean_str(features_df.at[x, "paper_id"]) else 1, float(features_df.at[x, "canonical_mz"])),
                )
                anchor_mz = float(features_df.at[same_def_sorted[0], "canonical_mz"])
                for x in same_def_sorted[1:]:
                    if abs(float(features_df.at[x, "canonical_mz"]) - anchor_mz) > 1.0:
                        features_df.at[x, "adduct"] = unk_add
                        features_df.at[x, "charge"] = 1

    # Assign stable compound IDs sorted by (paper_id presence, min paper_id, canonical_rt, min_mz)
    ordered_roots = sorted(
        clusters.keys(),
        key=lambda r: (
            0 if any(clean_str(features_df.at[i, "paper_id"]) for i in clusters[r]) else 1,
            min(clean_str(features_df.at[i, "paper_id"]) or "ZZZZ" for i in clusters[r]),
            float(np.median([features_df.at[i, "canonical_rt_dionex_min"] for i in clusters[r]])),
            min(float(features_df.at[i, "canonical_mz"]) for i in clusters[r]),
        ),
    )

    # Build auxiliary lookup from keller2008_putative_matches.csv (STRICTLY auxiliary note, NEVER formula/name!)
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
                    "err_ppm": float(kr["err_ppm"]) if pd.notna(kr.get("err_ppm")) else 0.0,
                })

    comp_rows = []
    for cidx, root in enumerate(ordered_roots, 1):
        cid = f"LCAT_E_CMP_{cidx:04d}"
        members = clusters[root]
        pids = sorted({p for i in members for p in clean_str(features_df.at[i, "paper_id"]).split(";") if p})
        pols = sorted({features_df.at[i, "polarity"] for i in members})
        rep_rt = round(float(np.median([features_df.at[i, "canonical_rt_dionex_min"] for i in members])), 3)
        rep_mz = round(float(min(features_df.at[i, "canonical_mz"] for i in members)), 5)

        sname, formula, smiles, inchikey, chem_class, annot_level = "", "", "", "", "unannotated", "Unannotated"
        is_mimic = False
        ckeys = sorted({feat_ckey[i] for i in members if i in feat_ckey})

        if ckeys and ckeys[0] in curated_by_ckey:
            sd = curated_by_ckey[ckeys[0]]
            sname = clean_str(sd.get("structural_name", ""))
            formula = clean_str(sd.get("neutral_formula", ""))
            smiles = clean_str(sd.get("smiles", ""))
            inchikey = clean_str(sd.get("inchikey", ""))
            chem_class = clean_str(sd.get("chemical_class", "")) or "annotated_paper"
            is_mimic = bool(sd.get("is_endogenous_lipid_mimic", False))
            src_tbl = clean_str(sd.get("source_tables", ""))
            if "Audit_v0.1.3" in src_tbl:
                annot_level = "Audit_v0.1.3_MS2_Confirmed"
            elif pids:
                annot_level = "MS2_confirmed_Paper"
            else:
                annot_level = "Known_adduct_or_TableS8_of_Paper"

        # Auxiliary Keller 2008 MS1-only hint (USER POLICY A4: NEVER overwrites name/formula/annotation_level!)
        keller_note = ""
        if keller_by_mz and annot_level == "Unannotated":
            hits_k = []
            for i in members:
                fmz = float(features_df.at[i, "canonical_mz"])
                frt = float(features_df.at[i, "canonical_rt_dionex_min"])
                fpol = features_df.at[i, "polarity"]
                for km in keller_by_mz:
                    if km["pol"] and km["pol"] != fpol:
                        continue
                    if abs(fmz - km["mz"]) / fmz * 1e6 <= 5.0 and (pd.isna(km["rt"]) or abs(frt - km["rt"]) <= 0.4):
                        hits_k.append((abs(km["err_ppm"]), km["name"], km["formula"]))
            if hits_k:
                hits_k.sort(key=lambda x: x[0])
                best_k = hits_k[0]
                keller_note = f"MS1_only_Keller2008: {best_k[1]}" + (f" [{best_k[2]}]" if best_k[2] else "")

        # USER POLICY A3: 4-tier recommended_action
        has_solvent = any(bool(features_df.at[i, "solvent_overlap_flag"]) for i in members)
        if is_mimic:
            rec_action = "WARN_QUANT_INTERFERENCE"
        elif annot_level in CONFIRMED_ANNOT_LEVELS:
            rec_action = "EXCLUDE_CONFIRMED_EXOGENOUS"
        elif has_solvent:
            rec_action = "EXCLUDE_SOLVENT_BACKGROUND"
        else:
            rec_action = "EXCLUDE_UNANNOTATED_LEACHABLE"

        for i in members:
            features_df.at[i, "compound_id"] = cid
            features_df.at[i, "is_endogenous_lipid_mimic"] = is_mimic
            features_df.at[i, "recommended_action"] = rec_action
            if has_solvent and not bool(features_df.at[i, "solvent_overlap_flag"]):
                # Propagate solvent flag consistently within solvent-background compound
                features_df.at[i, "solvent_overlap_flag"] = True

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
            "keller2008_putative_note": keller_note,
            "is_endogenous_lipid_mimic": bool(is_mimic),
            "solvent_overlap_flag": bool(has_solvent),
            "recommended_action": rec_action,
            "homologue_series_id": "",
            "homologue_step_name": "",
        })

    comp_df = pd.DataFrame(comp_rows)

    # 6) Smooth >=3-member STRICTLY MONOTONIC-RT Homologue Chains (PEG, PPG, PDMS, CH2)
    # Tightened mass tol (0.005 Da), smooth RT increments (0.02..1.5 min, max/min ratio <= 6x),
    # and skip curated non-polymer single-compound plasticizers/stabilizers (e.g. DEHA)!
    HOM_STEPS = [
        ("PPG", 58.04186),
        ("PEG", 44.02621),
        ("PDMS", 74.01885),
        ("CH2", 14.01565),
    ]
    SKIP_HOM_CLASSES = {"plastic_stabilizer", "plasticizer", "sterol_cholestadiene"}
    series_counter = 0
    assigned_comp = set()

    for pol in ("Pos", "Neg"):
        rep_by_c = comp_df[
            comp_df["polarities"].str.contains(pol)
            & (~comp_df["chemical_class"].isin(SKIP_HOM_CLASSES))
        ].sort_values("rep_mz").reset_index(drop=True)
        cids = rep_by_c["compound_id"].values
        mzs = rep_by_c["rep_mz"].values
        rts = rep_by_c["canonical_rt_dionex_min"].values

        for hname, step in HOM_STEPS:
            adj = {i: [] for i in range(len(cids))}
            in_deg = [0] * len(cids)
            for i in range(len(cids)):
                if cids[i] in assigned_comp:
                    continue
                target_mz = mzs[i] + step
                j_lo = np.searchsorted(mzs, target_mz - 0.006)
                j_hi = np.searchsorted(mzs, target_mz + 0.006)
                best_j = None
                best_score = 1e9
                for j in range(j_lo, j_hi):
                    if cids[j] in assigned_comp:
                        continue
                    dm = abs((mzs[j] - mzs[i]) - step)
                    drt = rts[j] - rts[i]
                    if dm <= 0.005 and 0.02 <= drt <= 1.50:
                        sc = dm * 100.0 + drt * 0.1
                        if sc < best_score:
                            best_score = sc
                            best_j = j
                if best_j is not None:
                    adj[i].append(best_j)
                    in_deg[best_j] += 1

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
                        chain_rts = [rts[k] for k in chain]
                        drts = np.diff(chain_rts)
                        if np.all(drts > 0) and (float(drts.max()) / max(float(drts.min()), 0.05) <= 6.0):
                            series_counter += 1
                            sid = f"HOM_{pol.upper()}_{hname}_{series_counter:03d}"
                            for k in chain:
                                visited.add(k)
                                assigned_comp.add(cids[k])
                                comp_df.loc[comp_df["compound_id"] == cids[k], "homologue_series_id"] = sid
                                comp_df.loc[comp_df["compound_id"] == cids[k], "homologue_step_name"] = f"{hname}({step:.5f})"

    return comp_df, features_df


# ==============================================================================
# STANDARD LIBRARY EXPORTERS (MSP + MGF — FULL PARITY & NON-LEAKED PER-SPECTRUM RT)
# ==============================================================================
def write_standard_msp_and_mgf_v013(spec_df, feat_map, comp_map, msp_path, mgf_path, polarity):
    """
    Export strict matchms- & pyteomics-compatible v0.1.3 MSP & MGF:
    - PRECURSORMZ / PEPMASS = features.canonical_mz (with OBS_PRECURSORMZ & PREC_OFFSET_PPM preserved)
    - RETENTIONTIME (MSP, min) = spectra.dionex_rt_min (per-spectrum RT, NO canonical RT leakage!)
    - RTINSECONDS (MGF, sec) = round(spectra.dionex_rt_min * 60.0, 2)
    - Full metadata parity across MSP COMMENT and MGF headers!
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

            canon_mz = float(f["canonical_mz"])
            obs_mz = float(s["obs_prec_mz"])
            off_ppm = float(s["prec_offset_ppm"])
            spec_rt_min = round(float(s["dionex_rt_min"]), 3)
            spec_rt_sec = round(spec_rt_min * 60.0, 2)
            canon_rt_min = float(f["canonical_rt_dionex_min"])
            obs_rt_min = float(s["obs_rt_min"]) if pd.notna(s["obs_rt_min"]) else spec_rt_min
            charge = int(f["charge"]) if pd.notna(f["charge"]) and int(f["charge"]) > 0 else 1
            adduct = clean_str(f["adduct"]) or ("[M+H]+" if polarity == "Positive" else "[M-H]-")
            sname = clean_str(c["structural_name"])
            title_core = f"{s['spectrum_id']} | {fid}" + (f" | {sname}" if sname else "")
            title_core = re.sub(r"[\r\n]+", " ", title_core).strip()

            formula = clean_str(c["formula"])
            smiles = clean_str(c["smiles"])
            inchikey = clean_str(c["inchikey"])
            paper_id = clean_str(f["paper_id"])
            action = clean_str(s["recommended_action"])
            role = clean_str(f["library_role"])
            mimic = "True" if bool(f["is_endogenous_lipid_mimic"]) else "False"
            solv_ov = "True" if bool(f.get("solvent_overlap_flag", False)) else "False"
            tier = clean_str(s["quality_tier"])
            inst = clean_str(s["instrument"])
            inst_type = clean_str(s["analyzer_type"])
            ce = clean_str(s["collision_energy"])
            acq = clean_str(s["acq_mode"])
            hom_id = clean_str(c["homologue_series_id"])
            keller_hint = clean_str(c.get("keller2008_putative_note", "")).replace(";", ",")

            # Unified metadata pairs written to BOTH MSP COMMENT and MGF headers
            meta_kv = [
                ("LCAT_SPEC", s["spectrum_id"]),
                ("LCAT_FEAT", fid),
                ("LCAT_CMP", cid),
                ("VERSION", VERSION),
                ("LIBRARY_ROLE", role),
                ("QUALITY", tier),
                ("ACTION", action),
                ("ENDOGENOUS_MIMIC", mimic),
                ("SOLVENT_OVERLAP", solv_ov),
                ("ACQ_MODE", acq),
                ("CONFIDENCE", clean_str(f["confidence_tier"])),
                ("N_PLATFORMS", str(int(f["n_platforms_detected"]))),
                ("OBS_PRECURSORMZ", f"{obs_mz:.5f}"),
                ("PREC_OFFSET_PPM", f"{off_ppm:+.2f}"),
                ("CANONICAL_RT", f"{canon_rt_min:.3f}"),
                ("OBS_RT", f"{obs_rt_min:.3f}"),
            ]
            if paper_id:
                meta_kv.append(("PAPER_ID", paper_id))
            if pd.notna(s["precursor_purity"]):
                meta_kv.append(("PURITY", f"{float(s['precursor_purity']):.3f}"))
            if pd.notna(s["ms2_snr"]):
                meta_kv.append(("SNR", f"{float(s['ms2_snr']):.1f}"))
            if pd.notna(s["cross_plat_ms2_max_cos"]):
                meta_kv.append(("XPLAT_COS", f"{float(s['cross_plat_ms2_max_cos']):.3f}"))
            if pd.notna(f["rt_bruker_min"]):
                meta_kv.append(("RT_BRUKER", f"{float(f['rt_bruker_min']):.3f}"))
            if pd.notna(f["rt_qehf_min"]):
                meta_kv.append(("RT_QEHF", f"{float(f['rt_qehf_min']):.3f}"))
            if pd.notna(f["rt_agilent_min"]):
                meta_kv.append(("RT_AGILENT", f"{float(f['rt_agilent_min']):.3f}"))
            if pd.notna(f["rt_exploris_min"]):
                meta_kv.append(("RT_EXPLORIS", f"{float(f['rt_exploris_min']):.3f}"))
            if hom_id:
                meta_kv.append(("HOMOLOGUE", hom_id))
            if bool(s.get("ms2_conflict_flag", False)):
                meta_kv.append(("MS2_CONFLICT", "True"))
            if keller_hint:
                meta_kv.append(("KELLER2008_MS1_HINT", keller_hint))

            comment_str = ";".join(f"{k}={v}" for k, v in meta_kv)

            # ---- MSP ----
            fmsp.write(f"NAME: {title_core}\n")
            fmsp.write(f"PRECURSORMZ: {canon_mz:.5f}\n")
            fmsp.write(f"PRECURSORTYPE: {adduct}\n")
            fmsp.write(f"RETENTIONTIME: {spec_rt_min:.3f}\n")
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

            # ---- MGF (full header parity with MSP!) ----
            ch_sign = "+" if polarity == "Positive" else "-"
            fmgf.write("BEGIN IONS\n")
            fmgf.write(f"TITLE={title_core}\n")
            fmgf.write(f"PEPMASS={canon_mz:.5f}\n")
            fmgf.write(f"CHARGE={charge}{ch_sign}\n")
            fmgf.write(f"RTINSECONDS={spec_rt_sec:.2f}\n")
            fmgf.write(f"IONMODE={polarity}\n")
            fmgf.write(f"ADDUCT={adduct}\n")
            fmgf.write(f"SPECTRUMID={s['spectrum_id']}\n")
            fmgf.write(f"FEATURE_ID={fid}\n")
            fmgf.write(f"COMPOUND_ID={cid}\n")
            fmgf.write(f"INSTRUMENTTYPE={inst_type}\n")
            fmgf.write(f"INSTRUMENT={inst}\n")
            fmgf.write(f"COLLISION_ENERGY={ce}\n")
            for k, v in meta_kv:
                if k in ("LCAT_SPEC", "LCAT_FEAT", "LCAT_CMP"):
                    continue
                fmgf.write(f"{k}={v}\n")
            if formula:
                fmgf.write(f"FORMULA={formula}\n")
            if smiles:
                fmgf.write(f"SMILES={smiles}\n")
            if inchikey:
                fmgf.write(f"INCHIKEY={inchikey}\n")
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
            f.write("INSTRUMENTTYPE: QTOF\n")
            f.write(f"INSTRUMENT: {s['instrument']}\n")
            f.write(f"COLLISIONENERGY: {s['ce']}\n")
            f.write(f"COMMENT: VERSION={VERSION};QUARANTINE=True;REASON=Bruker_QTOF_Detector_Ringing_Ghost;PAPER_ID={s['paper_id']};SOURCE={s['source']}\n")
            f.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                f.write(f"{m:.5f} {i:.3f}\n")
            f.write("\n")
    return n


# ==============================================================================
# MAIN v0.1.3 END-TO-END BUILDER
# ==============================================================================
def main():
    t0 = time.time()
    print(f"=== Building LipidCAT Eppendorf Reference Database {VERSION} (End-to-End Reproducible) ===", flush=True)

    # 1. Load Stage 2 deliverables + RT mappers + Stage 1 audited tables
    splash_df = pd.read_csv(SPLASH_CSV)
    solv_df = pd.read_csv(SOLVENT_CSV)
    struct_df = pd.read_csv(STRUCT_CSV)
    curated_cmp_df = pd.read_csv(CURATED_CMP_CSV)
    keller_df = pd.read_csv(KELLER_CSV) if KELLER_CSV.exists() else pd.DataFrame()
    adduct_links_df = pd.read_csv(ADDUCT_LINKS_CSV) if ADDUCT_LINKS_CSV.exists() else pd.DataFrame()
    br2023_df = pd.read_parquet(BR2023_PQ)
    rt_map = CrossLCRTMappers()

    print(
        f"Loaded Stage 2 inputs: SPLASH={len(splash_df)} (M0/M+1/M+2/InSrc), Solvent={len(solv_df)}, "
        f"Bruker2023={len(br2023_df)}, CuratedCmp={len(curated_cmp_df)}, StructRows={len(struct_df)}, "
        f"Keller={len(keller_df)}, AdductLinks={len(adduct_links_df)}",
        flush=True,
    )

    paper_recall = pd.read_csv(PAPER_RECALL_CSV)
    new_pos = pd.read_csv(NEW_POS_CSV)
    new_neg = pd.read_csv(NEW_NEG_CSV)

    # Load MS1 tables for exact per-platform observed m/z & RT enrichment
    qe_pos_ms1 = pd.read_parquet(QE_P_MS1_PQ)
    qe_neg_ms1 = pd.read_parquet(QE_N_MS1_PQ)
    ag_pos_ms1 = pd.read_parquet(AG_P_MS1_PQ)
    ag_neg_ms1 = pd.read_parquet(AG_N_MS1_PQ)
    ex_pos_ms1 = pd.read_parquet(EX_P_MS1_PQ)
    ex_neg_ms1 = pd.read_parquet(EX_N_MS1_PQ)

    # Lookup map of theoretical exact m/z for curated Paper Table S7/S22 ions (for MS1 outlier rejection!)
    theo_mz_by_pid_add = {}
    for _, sr in struct_df.iterrows():
        key = (clean_str(sr["polarity"]), clean_str(sr["paper_id"]), normalize_adduct_syntax(sr["adduct"]))
        theo_mz_by_pid_add[key] = float(sr["exact_adduct_mz"])

    def lookup_ms1(df, mz_col, rt_col, target_mz, target_rt, tol_ppm=15.0, tol_rt=0.6):
        if pd.isna(target_rt):
            return np.nan, np.nan
        mzs = df[mz_col].values
        rts = df[rt_col].values
        c = np.where((np.abs(mzs - target_mz) / target_mz * 1e6 <= tol_ppm) & (np.abs(rts - target_rt) <= tol_rt))[0]
        if len(c) == 0:
            return np.nan, np.nan
        best = c[np.argmin(np.abs(mzs[c] - target_mz))]
        return float(mzs[best]), float(rts[best])

    def compute_canonical_mz(obs_list, fallback_mz, theo_mz=None):
        """
        Orbitrap-anchored consensus m/z (Exploris=4.0, QEHF=3.0, Agilent=1.5, Bruker=1.0)
        with outlier rejection (>8 ppm from curated theoretical m/z when >=1 instrument <=5 ppm,
        or >10 ppm from cross-platform median when >=3 instruments).
        """
        if not obs_list:
            return float(fallback_mz)
        pts = list(obs_list)
        if theo_mz is not None and len(pts) >= 2:
            inliers = [x for x in pts if abs(x[0] - theo_mz) / theo_mz * 1e6 <= 8.0]
            if inliers and any(abs(x[0] - theo_mz) / theo_mz * 1e6 <= 5.0 for x in inliers):
                pts = inliers
        if len(pts) >= 3:
            med = float(np.median([x[0] for x in pts]))
            inliers = [x for x in pts if abs(x[0] - med) / med * 1e6 <= 10.0]
            if inliers:
                pts = inliers
        return float(np.average([x[0] for x in pts], weights=[x[1] for x in pts]))

    # 2. Construct unified ion-level features + CLEAN quarantine_artifacts (ONLY truly excluded artifacts!)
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

    # 2a. Paper 268 UBQ rows -> 255 real unique features (11 ringing ghosts quarantined; P0007 & P0156 merged!)
    merged_paper_aliases = {}
    for _, r in paper_recall.iterrows():
        pol = clean_str(r["polarity"])
        pid = clean_str(r["contaminant_id"])
        pmz = float(r["paper_mz"])
        prt = float(r["paper_rt"])
        adduct = normalize_adduct_syntax(r["adduct"])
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

        # Pre-merge exact Paper 268 duplicates (P0007 -> P0001 669.44, P0156 -> P0151 325.18)
        if (pol, pid) in PAPER_EXACT_DUPS:
            tgt_pol, tgt_pid, tgt_mz = PAPER_EXACT_DUPS[(pol, pid)]
            merged_paper_aliases[(tgt_pol, tgt_pid, round(tgt_mz, 1))] = pid
            continue

        # SPLASH screen (should be 0 in Paper 255 UBQ)
        sp = check_splash_feature(pmz, prt, pol, splash_df, is_paper=True, has_qehf=bool(r.get("qehf_det", False)))
        if sp is not None:
            add_quarantine(
                "splash_internal_standard", pol, pmz, prt, pid, sp["splash_name"], sp["splash_adduct"],
                f"Matched SPLASH deuterated lipid standard ({sp['splash_name']} {sp['splash_adduct']}, {sp['err_ppm']} ppm)",
                "Paper_268_UBQ_SPLASH_Check",
            )
            continue

        # Orbitrap-anchored consensus m/z (Exploris=4.0, QEHF=3.0, Agilent=1.5, Bruker=1.0)
        obs_mzs = []
        for pcol, det_col, w in [
            ("exploris_ppm", "exploris_det", 4.0),
            ("qehf_ppm", "qehf_det", 3.0),
            ("agilent_ppm", "agilent_eic", 1.5),
            ("bruker_ppm", "bruker_det", 1.0),
        ]:
            if bool(r.get(det_col, False)) and pd.notna(r.get(pcol)):
                mz_i = pmz * (1.0 + float(r[pcol]) * 1e-6)
                obs_mzs.append((mz_i, w))
        theo_mz = theo_mz_by_pid_add.get((pol, pid, adduct))
        canon_mz = compute_canonical_mz(obs_mzs, pmz, theo_mz=theo_mz)

        rt_br = float(r["bruker_rt"]) if pd.notna(r.get("bruker_rt")) else np.nan
        rt_qe = float(r["qehf_rt"]) if pd.notna(r.get("qehf_rt")) else np.nan
        rt_ag = float(r["agilent_rt"]) if pd.notna(r.get("agilent_rt")) else np.nan
        rt_ex = float(r["exploris_rt"]) if pd.notna(r.get("exploris_rt")) else np.nan
        if pd.notna(rt_ex) and rt_ex < 0.0:
            rt_ex = np.nan

        canon_rt = rt_br if pd.notna(rt_br) else (rt_qe if pd.notna(rt_qe) else prt)
        ag_src = "observed" if pd.notna(rt_ag) else "lowess_predicted"
        ex_src = "observed" if pd.notna(rt_ex) else "lowess_predicted"
        if pd.isna(rt_ag):
            rt_ag = rt_map.pred_agilent(canon_rt)
            if pd.isna(rt_ag):
                ag_src = "out_of_domain"
        if pd.isna(rt_ex):
            rt_ex = rt_map.pred_exploris(canon_rt, pol)
            if pd.isna(rt_ex):
                ex_src = "out_of_domain"

        plats = []
        if bool(r["bruker_det"]):
            plats.append("Bruker_maXisII")
        if bool(r["qehf_det"]):
            plats.append("Thermo_QExactive_HF")
        if bool(r["agilent_eic"]) or bool(r["agilent_feat"]):
            plats.append("Agilent_6546_QTOF")
        if bool(r["exploris_det"]):
            plats.append("Thermo_Exploris240")

        # Solvent overlap check (USER POLICY A3: retained in features with EXCLUDE_SOLVENT_BACKGROUND,
        # NOT placed in quarantine_artifacts!)
        solv = check_solvent_match(canon_mz, canon_rt, pol, solv_df)
        solv_flag = solv is not None

        feat_rows.append({
            "feature_id": next_fid(pol),
            "compound_id": "",
            "polarity": pol,
            "source_origin": "Paper_268_UBQ",
            "paper_id": pid,
            "_source_fid": "",
            "known_adduct_parent_paper_id": "",
            "canonical_mz": round(canon_mz, 5),
            "paper_mz": round(pmz, 5),
            "charge": adduct_charge(adduct),
            "adduct": adduct,
            "canonical_rt_dionex_min": round(canon_rt, 3),
            "rt_bruker_min": round(rt_br, 3) if pd.notna(rt_br) else np.nan,
            "rt_qehf_min": round(rt_qe, 3) if pd.notna(rt_qe) else np.nan,
            "rt_agilent_min": round(rt_ag, 3) if pd.notna(rt_ag) else np.nan,
            "rt_agilent_source": ag_src,
            "rt_exploris_min": round(rt_ex, 3) if pd.notna(rt_ex) else np.nan,
            "rt_exploris_source": ex_src,
            "n_platforms_detected": len(plats),
            "platforms_list": ";".join(plats),
            "blank_evidence_tier": "Strong_MultiPlat_SameDayBlk" if (bool(r["bruker_det"]) and bool(r["qehf_det"])) else "Paper_UBQ_Curated",
            "solvent_overlap_flag": solv_flag,
            "solvent_overlap_source": solv["solvent_source"] if solv_flag else "",
            "is_endogenous_lipid_mimic": False,
            "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
            "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
            "n_spectra_total": 0,
            "n_spectra_AHigh": 0,
            "best_ms2_tier": "D_NoMS2",
            "ms2_conflict_flag": False,
        })

    # Attach merged Paper duplicate alias IDs (P0001;P0007, P0151;P0156)
    for f in feat_rows:
        mkey = (f["polarity"], f["paper_id"], round(f["paper_mz"], 1))
        if mkey in merged_paper_aliases:
            f["paper_id"] = f"{f['paper_id']};{merged_paper_aliases[mkey]}"

    paper_pos_arr = [(f["canonical_mz"], f["canonical_rt_dionex_min"]) for f in feat_rows if f["polarity"] == "Pos"]
    paper_neg_arr = [(f["canonical_mz"], f["canonical_rt_dionex_min"]) for f in feat_rows if f["polarity"] == "Neg"]

    # 2b. Newly discovered >=3-platform Pos & Neg features (with expanded SPLASH M0/M+1/M+2/InSource screen!)
    n_splash_caught = 0
    n_paper_dedup = 0
    for pol, ndf in [("Pos", new_pos), ("Neg", new_neg)]:
        p_arr = paper_pos_arr if pol == "Pos" else paper_neg_arr
        qe_m = qe_pos_ms1 if pol == "Pos" else qe_neg_ms1
        ag_m = ag_pos_ms1 if pol == "Pos" else ag_neg_ms1
        ex_m = ex_pos_ms1 if pol == "Pos" else ex_neg_ms1
        fid_col = "bruker_fid" if pol == "Pos" else "qehf_fid"

        for _, r in ndf.iterrows():
            mz0 = float(r["mz"])
            rt0 = float(r["bruker_rt"]) if pol == "Pos" else float(r["qehf_rt"])
            sfid = clean_str(r.get(fid_col, ""))
            in_qehf = bool(r.get("in_qehf", False))

            # Expanded SPLASH decontamination (M0 + M+1/M+2 13C + [M+ACN+*]+ + InSource!)
            sp = check_splash_feature(mz0, rt0, pol, splash_df, is_paper=False, has_qehf=in_qehf)
            if sp is not None:
                n_splash_caught += 1
                add_quarantine(
                    "splash_internal_standard", pol, mz0, rt0, "", sp["splash_name"], sp["splash_adduct"],
                    f"SPLASH Lipidomix deuterated internal standard ({sp['splash_name']} {sp['splash_adduct']} [{sp['isotopologue_type']}], {sp['err_ppm']} ppm); excluded from features",
                    f"Newly_Discovered_{pol}",
                )
                continue

            # Dedup against Paper UBQ
            if any(abs(mz0 - pm) / pm * 1e6 <= 15.0 and abs(rt0 - prt) <= 0.45 for pm, prt in p_arr):
                n_paper_dedup += 1
                continue

            # Lookup observed m/z & RT across platforms for Orbitrap-anchored canonical_mz
            rt_br = rt0 if (pol == "Pos" and bool(r.get("in_bruker", False))) else np.nan
            mz_br = mz0 if pd.notna(rt_br) else np.nan

            mz_qe, rt_qe = lookup_ms1(qe_m, "mz", "rt_min", mz0, rt0, 15.0, 0.5) if in_qehf else (np.nan, np.nan)
            pred_ag = rt_map.pred_agilent(rt0)
            mz_ag, rt_ag = lookup_ms1(ag_m, "mz", "rt_min", mz0, pred_ag, 15.0, 0.6) if bool(r.get("in_agilent", False)) else (np.nan, np.nan)
            pred_ex = rt_map.pred_exploris(rt0, pol)
            mz_ex, rt_ex = lookup_ms1(ex_m, "mz", "rt_min", mz0, pred_ex, 15.0, 0.9) if bool(r.get("in_exploris", False)) else (np.nan, np.nan)
            if pd.notna(rt_ex) and rt_ex < 0.0:
                rt_ex = np.nan

            obs_mzs = []
            if pd.notna(mz_ex):
                obs_mzs.append((mz_ex, 4.0))
            if pd.notna(mz_qe):
                obs_mzs.append((mz_qe, 3.0))
            if pd.notna(mz_ag):
                obs_mzs.append((mz_ag, 1.5))
            if pd.notna(mz_br):
                obs_mzs.append((mz_br, 1.0))
            canon_mz = compute_canonical_mz(obs_mzs, mz0)
            canon_rt = rt_br if pd.notna(rt_br) else (rt_qe if pd.notna(rt_qe) else rt0)

            ag_src = "observed" if pd.notna(rt_ag) else ("lowess_predicted" if pd.notna(pred_ag) else "out_of_domain")
            ex_src = "observed" if pd.notna(rt_ex) else ("lowess_predicted" if pd.notna(pred_ex) else "out_of_domain")
            if pd.isna(rt_ag):
                rt_ag = pred_ag
            if pd.isna(rt_ex):
                rt_ex = pred_ex

            plats = []
            if bool(r.get("in_bruker", False)) or bool(r.get("in_bruker_dda", False)):
                plats.append("Bruker_maXisII")
            if in_qehf:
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

            # Solvent check (USER POLICY A3: retained with EXCLUDE_SOLVENT_BACKGROUND, NOT in quarantine_artifacts!)
            solv = check_solvent_match(canon_mz, canon_rt, pol, solv_df)
            solv_flag = solv is not None

            feat_rows.append({
                "feature_id": next_fid(pol),
                "compound_id": "",
                "polarity": pol,
                "source_origin": f"Newly_Discovered_ge3Plat_{pol}",
                "paper_id": "",
                "_source_fid": sfid,
                "known_adduct_parent_paper_id": "",
                "canonical_mz": round(canon_mz, 5),
                "paper_mz": np.nan,
                "charge": 1,
                "adduct": "[M+H]+" if pol == "Pos" else "[M-H]-",
                "canonical_rt_dionex_min": round(canon_rt, 3),
                "rt_bruker_min": round(rt_br, 3) if pd.notna(rt_br) else np.nan,
                "rt_qehf_min": round(rt_qe, 3) if pd.notna(rt_qe) else np.nan,
                "rt_agilent_min": round(rt_ag, 3) if pd.notna(rt_ag) else np.nan,
                "rt_agilent_source": ag_src,
                "rt_exploris_min": round(rt_ex, 3) if pd.notna(rt_ex) else np.nan,
                "rt_exploris_source": ex_src,
                "n_platforms_detected": len(plats),
                "platforms_list": ";".join(plats),
                "blank_evidence_tier": blk_tier,
                "solvent_overlap_flag": solv_flag,
                "solvent_overlap_source": solv["solvent_source"] if solv_flag else "",
                "is_endogenous_lipid_mimic": False,
                "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
                "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
                "n_spectra_total": 0,
                "n_spectra_AHigh": 0,
                "best_ms2_tier": "D_NoMS2",
                "ms2_conflict_flag": False,
            })

    # 2c. Ensure S22_FA22_1 endogenous mimic is present (positive integer charge!)
    existing_pids = {p for f in feat_rows for p in clean_str(f["paper_id"]).split(";") if p}
    existing_link_ckeys = set(adduct_links_df["parent_compound_key"].dropna().astype(str)) if len(adduct_links_df) > 0 else set()
    for _, sr in struct_df[struct_df["paper_source_table"] == "Table_S22_NAH_FA"].iterrows():
        spid = clean_str(sr["paper_id"])
        sck = clean_str(sr["compound_key"])
        if spid in existing_pids or sck in existing_link_ckeys:
            continue
        spol = clean_str(sr["polarity"])
        smz = float(sr["obs_exploris_mz"]) if pd.notna(sr.get("obs_exploris_mz")) else float(sr["exact_adduct_mz"])
        srt = float(sr["paper_rt_min"])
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
        ag_src = "observed" if pd.notna(rt_ag) else ("lowess_predicted" if pd.notna(pred_ag) else "out_of_domain")
        ex_src = "observed" if pd.notna(rt_ex) else ("observed" if pd.notna(sr.get("obs_exploris_rt_min")) else "lowess_predicted")
        if pd.isna(rt_ex) and pd.notna(sr.get("obs_exploris_rt_min")):
            rt_ex = float(sr["obs_exploris_rt_min"])
        add_s = normalize_adduct_syntax(sr["adduct"])
        feat_rows.append({
            "feature_id": next_fid(spol),
            "compound_id": "",
            "polarity": spol,
            "source_origin": "Paper_TableS22_EndogenousMimic",
            "paper_id": spid,
            "_source_fid": "",
            "known_adduct_parent_paper_id": "",
            "canonical_mz": round(smz, 5),
            "paper_mz": round(float(sr["exact_adduct_mz"]), 5),
            "charge": adduct_charge(add_s),  # ALWAYS positive integer 1/2!
            "adduct": add_s,
            "canonical_rt_dionex_min": round(srt, 3),
            "rt_bruker_min": np.nan,
            "rt_qehf_min": round(rt_qe, 3) if pd.notna(rt_qe) else np.nan,
            "rt_agilent_min": round(rt_ag, 3) if pd.notna(rt_ag) else (pred_ag if pd.notna(pred_ag) else np.nan),
            "rt_agilent_source": ag_src,
            "rt_exploris_min": round(rt_ex, 3) if pd.notna(rt_ex) else (pred_ex if pd.notna(pred_ex) else np.nan),
            "rt_exploris_source": ex_src,
            "n_platforms_detected": max(1, len(plats)),
            "platforms_list": ";".join(plats) if plats else "Thermo_Exploris240",
            "blank_evidence_tier": "Paper_UBQ_Curated",
            "solvent_overlap_flag": False,
            "solvent_overlap_source": "",
            "is_endogenous_lipid_mimic": True,
            "recommended_action": "WARN_QUANT_INTERFERENCE",
            "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
            "n_spectra_total": 0,
            "n_spectra_AHigh": 0,
            "best_ms2_tier": "D_NoMS2",
            "ms2_conflict_flag": False,
        })

    features_df = pd.DataFrame(feat_rows)

    # 2d. General within-polarity exact/near-duplicate merge (<=10 ppm & <=0.15 min)
    features_df, dedup_log = deduplicate_features(features_df)
    print(
        f"Features built: total={len(features_df)} (Pos={(features_df['polarity']=='Pos').sum()}, Neg={(features_df['polarity']=='Neg').sum()}) | "
        f"SPLASH excluded={n_splash_caught}, Paper dedup={n_paper_dedup}, General dedup merged={len(dedup_log)}, Quarantine={len(quar_rows)}",
        flush=True,
    )

    # 3. Group into compounds + exact curated adduct labels + smooth homologue chains + auxiliary Keller note
    comp_df, features_df = build_compounds_and_homologues(features_df, curated_cmp_df, struct_df, adduct_links_df, keller_df)
    print(
        f"Compounds built: {len(comp_df)} | Actions={comp_df['recommended_action'].value_counts().to_dict()} | "
        f"Endogenous mimics={int(comp_df['is_endogenous_lipid_mimic'].sum())} cmp ({int(features_df['is_endogenous_lipid_mimic'].sum())} feat) | "
        f"Homologues={comp_df[comp_df['homologue_series_id']!='']['homologue_series_id'].nunique()} chains",
        flush=True,
    )

    # 4. Collect & sanitize ALL child MS2 spectra from ALL 4 platforms + 2023 Bruker CSV (demoted from Core_AHigh!)
    feat_by_pol = {}
    for pol in ("Pos", "Neg"):
        sub = features_df[features_df["polarity"] == pol]
        pid_sets = [set(x for x in clean_str(p).split(";") if x) for p in sub["paper_id"].values]
        feat_by_pol[pol] = (
            sub.index.values,
            sub["canonical_mz"].values,
            sub["canonical_rt_dionex_min"].values,
            pid_sets,
            sub["feature_id"].values,
        )

    def match_feature(pol, pmz, rt_dionex, paper_id="", tol_ppm=20.0, tol_rt=0.50):
        """
        RT-guarded feature matching for BOTH Priority 1 (paper_id) AND Priority 2 (m/z + RT)!
        Eliminates all 1-4 min off-RT spectrum misattachments!
        """
        idxs, mzs, rts, pid_sets, fids = feat_by_pol[pol]
        if paper_id:
            p_cands = [
                k for k in range(len(fids))
                if (paper_id in pid_sets[k])
                and (abs(mzs[k] - pmz) / pmz * 1e6 <= 30.0)
                and (abs(rts[k] - rt_dionex) <= tol_rt)
            ]
            if p_cands:
                best = min(p_cands, key=lambda k: abs(mzs[k] - pmz) / pmz * 1e6 + abs(rts[k] - rt_dionex) * 10.0)
                return fids[best], float(mzs[best]), float(rts[best])
        cand = np.where((np.abs(mzs - pmz) / pmz * 1e6 <= tol_ppm) & (np.abs(rts - rt_dionex) <= tol_rt))[0]
        if len(cand) == 0:
            return None, np.nan, np.nan
        scores = (np.abs(mzs[cand] - pmz) / pmz * 1e6) / 10.0 + np.abs(rts[cand] - rt_dionex) * 2.0
        best = cand[np.argmin(scores)]
        return fids[best], float(mzs[best]), float(rts[best])

    raw_specs = []
    quar_specs = []
    n_splash_spec_quar = 0
    feat_is_paper_map = dict(zip(features_df["feature_id"], features_df["source_origin"] == "Paper_268_UBQ"))
    quar_ghost_lookup = {
        (q["polarity"], q["paper_id"], round(q["mz"], 1)): q
        for q in quar_rows if q["artifact_type"] == "bruker_qtof_ringing_ghost"
    }

    def ingest_spectrum(
        pol, inst, analyzer, acq_mode, ce, pmz, rt_obs, raw_peaks,
        purity, snr, max_bp, orig_tier, src_id, paper_id="", missed_apex=False
    ):
        nonlocal n_splash_spec_quar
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

        # Match to feature first so we only quarantine SPLASH scans that would otherwise attach to a feature
        # (and never falsely drop an authentic Paper_268_UBQ feature via an M+1/M+2 coincidence like P0025!)
        fid, canon_mz, canon_rt = match_feature(pol, pmz, rt_dionex, paper_id=clean_str(paper_id), tol_ppm=20.0, tol_rt=0.50)
        if fid is None:
            return

        is_paper_feat = bool(feat_is_paper_map.get(fid, False))
        sp_s = check_splash_spectrum(pmz, rt_dionex, pol, splash_df, inst, acq_mode)
        if sp_s is not None and not (is_paper_feat and sp_s["isotopologue_type"] != "M0"):
            n_splash_spec_quar += 1
            add_quarantine(
                "splash_internal_standard_spectrum", pol, pmz, rt_dionex, clean_str(paper_id),
                sp_s["splash_name"], sp_s["splash_adduct"],
                f"Spectrum {src_id} ({inst} {acq_mode} {ce}) for {fid} matched SPLASH {sp_s['splash_name']} {sp_s['splash_adduct']} [{sp_s['isotopologue_type']}] ({sp_s['err_ppm']} ppm); excluded from spectra",
                src_id,
            )
            return

        # Sanitize capping at min(obs_prec_mz, canonical_mz) + 2.0 so 0 peaks exceed EITHER precursor + 2.0 Da!
        cap_pmz = min(float(pmz), float(canon_mz))
        peaks = sanitize_spectrum(raw_peaks, cap_pmz, instrument=inst)
        if not peaks:
            return

        abs_drt = abs(rt_dionex - canon_rt)
        tier, low_cut, p_strict, p_iso, n_pks, n_nonprec5, needs_1frag_v = recompute_spectrum_metrics_and_tier(
            peaks, canon_mz, purity, snr, max_bp, orig_tier, inst,
            acq_mode=acq_mode, missed_apex=missed_apex, abs_drt=abs_drt
        )
        if tier == "D_NoMS2":
            return

        off_ppm = round((float(pmz) - float(canon_mz)) / float(canon_mz) * 1e6, 2)
        raw_specs.append({
            "feature_id": fid,
            "polarity": pol,
            "instrument": inst,
            "analyzer_type": analyzer,
            "acq_mode": acq_mode,
            "collision_energy": ce,
            "precursor_mz": round(float(canon_mz), 5),
            "obs_prec_mz": round(float(pmz), 5),
            "prec_offset_ppm": off_ppm,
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
            "_needs_1frag_verify": needs_1frag_v,
        })

    # 4a. Bruker 2024 Targeted CID40 (Pos)
    df_bt = pd.read_parquet(BR_TGT40_PQ)
    for idx, r in df_bt.iterrows():
        pmz = float(r["ms1_mz"]) if pd.notna(r.get("ms1_mz")) else (float(r["obs_prec_mz"]) if pd.notna(r.get("obs_prec_mz")) else float(r["target_mz"]))
        rt = float(r["apex_rt_min"]) if pd.notna(r.get("apex_rt_min")) else float(r["sched_rt_min"])
        orig_t = "C_LowSignal" if r.get("status") != "ok" else "A_High"
        pid_g = ""
        for gp, gpid, gmz in RINGING_GHOST_KEYS:
            if gp == "Pos" and abs(pmz - gmz) < 0.03:
                pid_g = gpid
                break
        ingest_spectrum(
            "Pos", "Bruker_maXisII", "QTOF", "Targeted_CID", "CID40", pmz, rt, r["consensus_ms2"],
            r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan),
            orig_t, f"BR24_Tgt_{idx+1:03d}", paper_id=pid_g
        )

    # 4b. Bruker 2024 DDA Pos & Neg (CID20 & CID40)
    for pol, pth in [("Pos", BR_DDAP_PQ), ("Neg", BR_DDAN_PQ)]:
        df_bd = pd.read_parquet(pth)
        for _, r in df_bd.iterrows():
            ce = clean_str(r["ce"])
            orig_t = "C_LowSignal" if r.get("status") != "ok" else "A_High"
            ingest_spectrum(
                pol, "Bruker_maXisII", "QTOF", "DDA_CID", ce, float(r["precursor_mz"]), float(r["rt_min"]),
                r["consensus_ms2"], r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan),
                r.get("max_ms2_bp", np.nan), orig_t, r["dda_id"]
            )

    # 4c. Bruker 2023 Cleaned CSV (Pos & Neg, CID 20/40/60 — demoted out of Core_AHigh per User Policy A2!)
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

    # 4d. Thermo QE HF Stage B (honest acq_mode = Targeted_Inclusion_sHCD!)
    for pol, ce_name, pth in [
        ("Pos", "sHCD15-20-25", QE_P20_PQ),
        ("Pos", "sHCD35-40-45", QE_P40_PQ),
        ("Neg", "sHCD15-20-25", QE_N20_PQ),
        ("Neg", "sHCD35-40-45", QE_N40_PQ),
    ]:
        df_q = pd.read_parquet(pth)
        for _, r in df_q.iterrows():
            ingest_spectrum(
                pol, "Thermo_QExactive_HF", "Orbitrap", "Targeted_Inclusion_sHCD", ce_name,
                float(r["precursor_mz"]), float(r["rt_min"]), r["consensus_ms2"],
                r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan),
                r["quality_tier"], r["ms2_id"], paper_id=clean_str(r.get("paper_ubq_id", ""))
            )

    # 4e. Agilent 6546 Targeted CID40 (Pos & Neg)
    for pol, pth in [("Pos", AG_P40_PQ), ("Neg", AG_N40_PQ)]:
        df_a = pd.read_parquet(pth)
        for idx, r in df_a.iterrows():
            pmz = float(r["ref_prec_mz"]) if pd.notna(r.get("ref_prec_mz")) else float(r["target_mz"])
            rt = float(r["apex_rt_min"]) if pd.notna(r.get("apex_rt_min")) else float(r["sched_rt_min"])
            ingest_spectrum(
                pol, "Agilent_6546_QTOF", "QTOF", "Targeted_CID", "CID40", pmz, rt, r["consensus_ms2"],
                r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan),
                r["quality_tier"], f"AG_{pol}_Tgt_{idx+1:03d}", paper_id=clean_str(r.get("contaminant_id", ""))
            )

    # 4f. Thermo Exploris 240 Targeted sHCD30-40-50 (Pos Master & Neg E27; honor sched_rt_missed_apex!)
    for pol, pth in [("Pos", EX_P_MS2_PQ), ("Neg", EX_N_MS2_PQ)]:
        df_e = pd.read_parquet(pth)
        for _, r in df_e.iterrows():
            pmz = float(r["precursor_mz"]) if pd.notna(r.get("precursor_mz")) else float(r["target_mz"])
            rt = float(r["apex_rt_min"]) if pd.notna(r.get("apex_rt_min")) else float(r["sched_rt_min"])
            missed_ap = bool(r.get("sched_rt_missed_apex", False))
            ingest_spectrum(
                pol, "Thermo_Exploris240", "Orbitrap", "Targeted_sHCD", "sHCD30-40-50", pmz, rt, r["consensus_ms2"],
                r.get("precursor_purity", np.nan), r.get("ms2_snr", np.nan), r.get("max_ms2_bp", np.nan),
                r["quality_tier"], r["ms2_id"], paper_id=clean_str(r.get("contaminant_id", "")),
                missed_apex=missed_ap
            )

    spec_df = pd.DataFrame(raw_specs)
    # Deduplicate exact (feature_id, instrument, acq_mode, collision_energy) keeping best tier -> purity -> snr -> max_bp
    spec_df["_tr"] = spec_df["quality_tier"].map(TIER_RANK).fillna(0)
    spec_df["_pur"] = spec_df["precursor_purity"].fillna(-1.0)
    spec_df["_snr"] = spec_df["ms2_snr"].fillna(-1.0)
    spec_df["_bp"] = spec_df["max_ms2_bp"].fillna(-1.0)
    spec_df = (
        spec_df.sort_values(
            ["feature_id", "instrument", "acq_mode", "collision_energy", "_tr", "_pur", "_snr", "_bp"],
            ascending=[True, True, True, True, False, False, False, False],
        )
        .drop_duplicates(subset=["feature_id", "instrument", "acq_mode", "collision_energy"], keep="first")
        .drop(columns=["_tr", "_pur", "_snr", "_bp"])
        .reset_index(drop=True)
    )

    # 5. Cross-platform MS2 agreement, 1-fragment verification, ALL-CE + same-instrument + 2-vs-2 conflict gating!
    spec_df["cross_plat_ms2_max_cos"] = np.nan
    spec_df["ms2_conflict_flag"] = False
    spec_df["is_primary_representative"] = False

    f_mz_map = dict(zip(features_df["feature_id"], features_df["canonical_mz"]))

    # Step 5a: Verify 1-fragment A_High candidates across >=2 instruments (matched CE); demote unverified to B2_LowFrag!
    n_1frag_demoted = 0
    for fid, grp in spec_df.groupby("feature_id"):
        pmz = f_mz_map[fid]
        ah_rows = grp[grp["quality_tier"] == "A_High"]
        if not ah_rows["_needs_1frag_verify"].any():
            continue
        pks_c = {i: json.loads(spec_df.at[i, "peaks_json"]) for i in ah_rows.index}
        for i in ah_rows.index:
            if not bool(spec_df.at[i, "_needs_1frag_verify"]):
                continue
            inst_i = spec_df.at[i, "instrument"]
            ce_i = spec_df.at[i, "collision_energy"]
            ce_grp_i = next((g for g, s in CE_GROUPS.items() if ce_i in s), None)
            verified = False
            for j in ah_rows.index:
                if spec_df.at[j, "instrument"] == inst_i:
                    continue
                ce_j = spec_df.at[j, "collision_energy"]
                if ce_grp_i and ce_j not in CE_GROUPS[ce_grp_i]:
                    continue
                c85, na85, nb85 = cosine_noprec(pks_c[i], pks_c[j], pmz, min_mz=85.0)
                cfull, naf, nbf = cosine_noprec(pks_c[i], pks_c[j], pmz, min_mz=50.0)
                c_eff = c85 if (pd.notna(c85) and na85 >= 1 and nb85 >= 1) else cfull
                if pd.notna(c_eff) and c_eff >= 0.70:
                    verified = True
                    break
            if not verified:
                spec_df.at[i, "quality_tier"] = "B2_LowFrag"
                n_1frag_demoted += 1

    spec_df = spec_df.drop(columns=["_needs_1frag_verify"])

    # Step 5b: Comprehensive conflict detection on ALL matched-CE groups (A_High), same-instrument pairs,
    # NO na>=3 bypass, AND 2-vs-2 cluster-split detection!
    n_conflicts = 0
    for fid, grp in spec_df.groupby("feature_id"):
        pmz = f_mz_map[fid]
        ah = grp[grp["quality_tier"] == "A_High"]
        if len(ah) >= 2:
            pks_c = {i: json.loads(spec_df.at[i, "peaks_json"]) for i in ah.index}
            for ce_grp_name, ce_set in CE_GROUPS.items():
                sub = ah[ah["collision_energy"].isin(ce_set)]
                if len(sub) < 2:
                    continue
                idxs = sub.index.tolist()
                # Compute full pairwise cosine matrix (both >=85 Da and full-range fallback)
                pair_c85 = {}
                pair_ceff = {}
                for ii in range(len(idxs)):
                    for jj in range(ii + 1, len(idxs)):
                        i, j = idxs[ii], idxs[jj]
                        c85, na85, nb85 = cosine_noprec(pks_c[i], pks_c[j], pmz, min_mz=85.0)
                        cfull, naf, nbf = cosine_noprec(pks_c[i], pks_c[j], pmz, min_mz=50.0)
                        pair_c85[(i, j)] = pair_c85[(j, i)] = (c85, na85, nb85)
                        ceff = c85 if (pd.notna(c85) and na85 >= 1 and nb85 >= 1) else cfull
                        pair_ceff[(i, j)] = pair_ceff[(j, i)] = (ceff, naf, nbf)

                # 1) Cross-platform max cosine & conflict check (NO na>=3 bypass!)
                for i in idxs:
                    inst_i = spec_df.at[i, "instrument"]
                    x_c85 = []
                    x_ceff = []
                    for j in idxs:
                        if spec_df.at[j, "instrument"] == inst_i:
                            continue
                        c85, na85, nb85 = pair_c85[(i, j)]
                        ceff, naf, nbf = pair_ceff[(i, j)]
                        if pd.notna(c85):
                            x_c85.append(c85)
                        if pd.notna(ceff):
                            x_ceff.append(ceff)
                    if x_c85:
                        spec_df.at[i, "cross_plat_ms2_max_cos"] = round(float(max(x_c85)), 4)
                    if (x_c85 and max(x_c85) < 0.30) or (x_ceff and max(x_ceff) < 0.30):
                        spec_df.at[i, "ms2_conflict_flag"] = True

                # 2) Same-instrument same-CE conflict check (e.g. Bruker Targeted vs DDA CID40!)
                for ii in range(len(idxs)):
                    for jj in range(ii + 1, len(idxs)):
                        i, j = idxs[ii], idxs[jj]
                        if spec_df.at[i, "instrument"] == spec_df.at[j, "instrument"]:
                            c85, na85, nb85 = pair_c85[(i, j)]
                            ceff, naf, nbf = pair_ceff[(i, j)]
                            # Flag same-instrument conflict when both spectra have >=2 fragments and cos < 0.30
                            if (pd.notna(c85) and na85 >= 2 and nb85 >= 2 and c85 < 0.30) or (
                                pd.notna(ceff) and naf >= 2 and nbf >= 2 and ceff < 0.30
                            ):
                                # If one of them agrees well (>=0.60) with another instrument while the other doesn't, flag the dissenter;
                                # otherwise flag both!
                                ci = spec_df.at[i, "cross_plat_ms2_max_cos"]
                                cj = spec_df.at[j, "cross_plat_ms2_max_cos"]
                                if pd.notna(ci) and pd.notna(cj) and ci >= 0.60 and cj < 0.30:
                                    spec_df.at[j, "ms2_conflict_flag"] = True
                                elif pd.notna(ci) and pd.notna(cj) and cj >= 0.60 and ci < 0.30:
                                    spec_df.at[i, "ms2_conflict_flag"] = True
                                else:
                                    spec_df.at[i, "ms2_conflict_flag"] = True
                                    spec_df.at[j, "ms2_conflict_flag"] = True

                # 3) Cluster-split / 2-vs-2 isomer split detection (catches POS_0034, 0093, 0138!)
                # Build graph of non-conflicted spectra in this CE group connected by ceff >= 0.40
                active = [i for i in idxs if not bool(spec_df.at[i, "ms2_conflict_flag"])]
                if len(active) >= 3 and len({spec_df.at[i, "instrument"] for i in active}) >= 2:
                    comp_adj = {i: set() for i in active}
                    has_hard_split = False
                    for ii in range(len(active)):
                        for jj in range(ii + 1, len(active)):
                            i, j = active[ii], active[jj]
                            c85, na85, nb85 = pair_c85[(i, j)]
                            ceff, naf, nbf = pair_ceff[(i, j)]
                            sc = c85 if (pd.notna(c85) and na85 >= 2 and nb85 >= 2) else ceff
                            if pd.notna(sc):
                                if sc >= 0.40:
                                    comp_adj[i].add(j)
                                    comp_adj[j].add(i)
                                elif sc < 0.30 and ((na85 >= 2 and nb85 >= 2) or (naf >= 2 and nbf >= 2)):
                                    has_hard_split = True
                    if has_hard_split:
                        # Connected components
                        seen = set()
                        comps = []
                        for node in active:
                            if node in seen:
                                continue
                            q = [node]
                            seen.add(node)
                            cc = []
                            while q:
                                cur = q.pop()
                                cc.append(cur)
                                for nb in comp_adj[cur]:
                                    if nb not in seen:
                                        seen.add(nb)
                                        q.append(nb)
                            comps.append(cc)
                        if len(comps) >= 2:
                            # Rank components by distinct instrument count
                            inst_counts = [len({spec_df.at[x, "instrument"] for x in cc}) for cc in comps]
                            max_ic = max(inst_counts)
                            n_max_comps = sum(1 for ic in inst_counts if ic == max_ic)
                            if n_max_comps >= 2:
                                # Tied split (e.g. 2-vs-2 or 1-vs-1): flag ALL spectra in the split!
                                for cc in comps:
                                    for x in cc:
                                        spec_df.at[x, "ms2_conflict_flag"] = True
                            else:
                                # Strict majority (e.g. 3-vs-1): flag minority cluster(s)
                                for cc, ic in zip(comps, inst_counts):
                                    if ic < max_ic:
                                        for x in cc:
                                            spec_df.at[x, "ms2_conflict_flag"] = True

            # 4) Cascade rule: if ALL ~40 eV A_High spectra of this feature conflicted,
            # also flag its ~20 eV / ~60 eV A_High spectra so a conflicted feature never stays in Core_AHigh!
            ah40 = ah[ah["collision_energy"].isin(CE_GROUPS["CE40"])]
            if len(ah40) >= 2 and bool(spec_df.loc[ah40.index, "ms2_conflict_flag"].all()):
                for i in ah.index:
                    spec_df.at[i, "ms2_conflict_flag"] = True

        # Also flag any B3_UnverifiedPurity_2023CSV spectrum that conflicts (<0.30) with 2024 A_High at matched CE
        b3_rows = grp[grp["quality_tier"] == "B3_UnverifiedPurity_2023CSV"]
        if len(b3_rows) > 0 and len(ah) > 0:
            for i in b3_rows.index:
                ce_i = spec_df.at[i, "collision_energy"]
                ce_grp_i = next((g for g, s in CE_GROUPS.items() if ce_i in s), None)
                if not ce_grp_i:
                    continue
                mates = ah[ah["collision_energy"].isin(CE_GROUPS[ce_grp_i])]
                if len(mates) == 0:
                    continue
                pi = json.loads(spec_df.at[i, "peaks_json"])
                c_list = []
                for j in mates.index:
                    pj = json.loads(spec_df.at[j, "peaks_json"])
                    c85, na85, nb85 = cosine_noprec(pi, pj, pmz, min_mz=85.0)
                    if pd.notna(c85) and na85 >= 2 and nb85 >= 2:
                        c_list.append(c85)
                if c_list:
                    spec_df.at[i, "cross_plat_ms2_max_cos"] = round(float(max(c_list)), 4)
                    if max(c_list) < 0.30:
                        spec_df.at[i, "ms2_conflict_flag"] = True

        # Select primary representative ONLY from non-conflicted A_High spectra!
        cand_clean = grp[(grp["quality_tier"] == "A_High") & (~spec_df.loc[grp.index, "ms2_conflict_flag"])]
        if len(cand_clean) > 0:
            best_i = max(
                cand_clean.index,
                key=lambda i: (
                    1 if spec_df.at[i, "collision_energy"] in CE_GROUPS["CE40"] else 0,
                    float(spec_df.at[i, "cross_plat_ms2_max_cos"]) if pd.notna(spec_df.at[i, "cross_plat_ms2_max_cos"]) else -1.0,
                    float(spec_df.at[i, "precursor_purity"]) if pd.notna(spec_df.at[i, "precursor_purity"]) else 0.0,
                    float(spec_df.at[i, "ms2_snr"]) if pd.notna(spec_df.at[i, "ms2_snr"]) else 0.0,
                ),
            )
            spec_df.at[best_i, "is_primary_representative"] = True

    n_conflicts = int(spec_df["ms2_conflict_flag"].sum())
    spec_df.insert(0, "spectrum_id", [f"LCAT_E_SPEC_{i+1:05d}" for i in range(len(spec_df))])

    # 6. Sync feature-level MS2 summaries, platforms_list (0 mismatches!), confidence_tier, library_role, and actions
    feat_action_map = dict(zip(features_df["feature_id"], features_df["recommended_action"]))
    spec_df["recommended_action"] = [feat_action_map[fid] for fid in spec_df["feature_id"]]

    core_mask = (spec_df["quality_tier"] == "A_High") & (~spec_df["ms2_conflict_flag"])
    ext_mask = spec_df["quality_tier"].isin(EXTENDED_TIERS)
    core_counts = spec_df[core_mask].groupby("feature_id").size().to_dict()
    ext_counts = spec_df[ext_mask].groupby("feature_id").size().to_dict()

    for fid, grp in spec_df.groupby("feature_id"):
        f_idx = features_df.index[features_df["feature_id"] == fid][0]
        # Sync platforms_list with every instrument having attached spectra (0 mismatches!)
        cur_plats = [p for p in clean_str(features_df.at[f_idx, "platforms_list"]).split(";") if p]
        for inst in grp["instrument"].unique():
            if inst and inst not in cur_plats:
                cur_plats.append(inst)
        features_df.at[f_idx, "platforms_list"] = ";".join(cur_plats)
        features_df.at[f_idx, "n_platforms_detected"] = len(cur_plats)

        n_tot = len(grp)
        n_a = int((grp["quality_tier"] == "A_High").sum())
        has_conf = bool(grp["ms2_conflict_flag"].any())
        best_t = max(grp["quality_tier"], key=lambda t: TIER_RANK.get(t, 0))
        features_df.at[f_idx, "n_spectra_total"] = n_tot
        features_df.at[f_idx, "n_spectra_AHigh"] = n_a
        features_df.at[f_idx, "best_ms2_tier"] = best_t
        features_df.at[f_idx, "ms2_conflict_flag"] = has_conf

        n_plat = len(cur_plats)
        has_qtof = ("Bruker_maXisII" in cur_plats) or ("Agilent_6546_QTOF" in cur_plats)
        has_orbi = ("Thermo_QExactive_HF" in cur_plats) or ("Thermo_Exploris240" in cur_plats)
        n_a_clean = int(core_counts.get(fid, 0))
        if (n_plat >= 3 or (n_plat >= 2 and has_qtof and has_orbi)) and n_a_clean >= 1:
            features_df.at[f_idx, "confidence_tier"] = "T1_Gold_MultiPlat"
        elif clean_str(features_df.at[f_idx, "paper_id"]) or n_plat >= 3:
            features_df.at[f_idx, "confidence_tier"] = "T2_Verified_UBQ_or_MultiPlat"
        else:
            features_df.at[f_idx, "confidence_tier"] = "T3_SinglePlat_HighQual"

    # Also ensure features with observed rt_*_min include that platform in platforms_list
    rt_plat_pairs = [
        ("rt_bruker_min", None, "Bruker_maXisII"),
        ("rt_qehf_min", None, "Thermo_QExactive_HF"),
        ("rt_agilent_min", "rt_agilent_source", "Agilent_6546_QTOF"),
        ("rt_exploris_min", "rt_exploris_source", "Thermo_Exploris240"),
    ]
    for f_idx in features_df.index:
        cur_plats = [p for p in clean_str(features_df.at[f_idx, "platforms_list"]).split(";") if p]
        for rcol, scol, pname in rt_plat_pairs:
            is_obs = pd.notna(features_df.at[f_idx, rcol]) and (scol is None or features_df.at[f_idx, scol] == "observed")
            if is_obs and pname not in cur_plats:
                cur_plats.append(pname)
        features_df.at[f_idx, "platforms_list"] = ";".join(cur_plats)
        features_df.at[f_idx, "n_platforms_detected"] = len(cur_plats)

    # Assign library_role, n_spectra_core_AHigh, n_spectra_extended, candidate_substatus
    roles, substatuses = [], []
    for _, fr in features_df.iterrows():
        fid = fr["feature_id"]
        n_core = int(core_counts.get(fid, 0))
        n_ext = int(ext_counts.get(fid, 0))
        n_tot = int(fr["n_spectra_total"])
        if n_core >= 1:
            roles.append("PRIMARY_MS2_CORE")
            substatuses.append("Primary_Core_AHigh")
        elif n_ext >= 1:
            roles.append("PRIMARY_MS2_EXTENDED")
            substatuses.append("Primary_Extended_B1_B2_B3_or_Conflict")
        else:
            roles.append("CANDIDATE_MS1_POOL")
            substatuses.append("MS1_Only" if n_tot == 0 else "C_LowSignal_Only")

    features_df["library_role"] = roles
    features_df["n_spectra_core_AHigh"] = [int(core_counts.get(fid, 0)) for fid in features_df["feature_id"]]
    features_df["n_spectra_extended"] = [int(ext_counts.get(fid, 0)) for fid in features_df["feature_id"]]
    features_df["candidate_substatus"] = substatuses

    # Drop internal helper column before export
    features_df = features_df.drop(columns=["_source_fid"])

    # Propagate compound-level library_role
    cmp_role = {}
    for cid, grp in features_df.groupby("compound_id"):
        cmp_role[cid] = max(grp["library_role"], key=lambda r: ROLE_RANK[r])
    comp_df["library_role"] = [cmp_role[cid] for cid in comp_df["compound_id"]]

    # Explicitly separated partition tables
    primary_df = features_df[features_df["library_role"].isin(["PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED"])].copy().reset_index(drop=True)
    cand_df = features_df[features_df["library_role"] == "CANDIDATE_MS1_POOL"].copy().reset_index(drop=True)
    assert len(primary_df) + len(cand_df) == len(features_df), "Partition size mismatch!"

    quar_df = pd.DataFrame(quar_rows)

    print(
        f"Spectra built: total={len(spec_df)} | tiers={spec_df['quality_tier'].value_counts().to_dict()} | "
        f"ms2_conflict_flag={n_conflicts} | 1frag_demoted={n_1frag_demoted} | splash_spec_quar={n_splash_spec_quar}",
        flush=True,
    )
    print(f"Library roles (features):  {features_df['library_role'].value_counts().to_dict()}", flush=True)
    print(f"Library roles (compounds): {comp_df['library_role'].value_counts().to_dict()}", flush=True)
    print(f"4-Tier Actions (compounds): {comp_df['recommended_action'].value_counts().to_dict()}", flush=True)

    # 7. Export Parquet & CSV tables
    tables = [
        ("compounds", comp_df),
        ("features", features_df),
        ("spectra", spec_df),
        ("quarantine_artifacts", quar_df),
        ("primary_ms2_features", primary_df),
        ("ms1_candidate_pool", cand_df),
    ]
    for name, df in tables:
        df.to_parquet(TABLES_DIR / f"{name}.parquet", index=False)
        df.to_csv(TABLES_DIR / f"{name}.csv", index=False)

    # 8. Export normalized SQLite database with explicit PRIMARY & FOREIGN KEYs
    if SQLITE_PATH.exists():
        SQLITE_PATH.unlink()
    conn = sqlite3.connect(str(SQLITE_PATH))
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
            keller2008_putative_note TEXT,
            is_endogenous_lipid_mimic INTEGER,
            solvent_overlap_flag INTEGER,
            recommended_action TEXT NOT NULL,
            homologue_series_id TEXT,
            homologue_step_name TEXT,
            library_role TEXT NOT NULL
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
            charge INTEGER NOT NULL,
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
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
        );
        CREATE TABLE primary_ms2_features (
            feature_id TEXT PRIMARY KEY REFERENCES features(feature_id),
            compound_id TEXT NOT NULL REFERENCES compounds(compound_id),
            polarity TEXT NOT NULL,
            source_origin TEXT,
            paper_id TEXT,
            known_adduct_parent_paper_id TEXT,
            canonical_mz REAL NOT NULL,
            paper_mz REAL,
            charge INTEGER NOT NULL,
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
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
        );
        CREATE TABLE ms1_candidate_pool (
            feature_id TEXT PRIMARY KEY REFERENCES features(feature_id),
            compound_id TEXT NOT NULL REFERENCES compounds(compound_id),
            polarity TEXT NOT NULL,
            source_origin TEXT,
            paper_id TEXT,
            known_adduct_parent_paper_id TEXT,
            canonical_mz REAL NOT NULL,
            paper_mz REAL,
            charge INTEGER NOT NULL,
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
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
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
            obs_prec_mz REAL NOT NULL,
            prec_offset_ppm REAL,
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
            is_primary_representative INTEGER,
            recommended_action TEXT NOT NULL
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
        CREATE INDEX idx_features_role ON features(library_role, recommended_action);
        CREATE INDEX idx_spectra_feat ON spectra(feature_id, quality_tier);
        """
    )
    for name, df in tables:
        df.to_sql(name, conn, if_exists="append", index=False)

    meta_kv = [
        ("version", VERSION),
        ("baseline_version", "v0.1.2"),
        ("build_mode", "end_to_end_reproducible_stage1_stage2"),
        ("scope_framing", "Bruker-seeded 4-platform cross-platform Eppendorf reference library"),
        ("build_timestamp_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
        ("n_compounds", str(len(comp_df))),
        ("n_features", str(len(features_df))),
        ("n_primary_ms2_features", str(len(primary_df))),
        ("n_ms1_candidate_pool", str(len(cand_df))),
        ("n_spectra", str(len(spec_df))),
        ("n_quarantine", str(len(quar_df))),
        ("action_policy", "4-tier: WARN_QUANT_INTERFERENCE / EXCLUDE_CONFIRMED_EXOGENOUS / EXCLUDE_SOLVENT_BACKGROUND / EXCLUDE_UNANNOTATED_LEACHABLE"),
        ("core_ahigh_policy", "2024 raw-verified spectra only (0 2023 CSV, 0 |dRT|>0.40m, 0 unflagged <0.30/2v2 conflicts, 0 forbidden mass-defect noise, 0 59.06-only, 0 unverified 1-frag)"),
    ]
    conn.executemany("INSERT INTO library_metadata(key, value) VALUES (?, ?)", meta_kv)
    conn.commit()
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    conn.close()
    assert len(fk_err) == 0, f"SQLite FK violations: {fk_err[:5]}"
    print("SQLite written & PRAGMA foreign_key_check = 0 violations!", flush=True)

    # 9. Export Standard MSP & MGF Libraries
    feat_map = features_df.set_index("feature_id").to_dict("index")
    comp_map = comp_df.set_index("compound_id").to_dict("index")

    lib_counts = {}
    for pol, pol_full in [("Pos", "Positive"), ("Neg", "Negative")]:
        pspec = spec_df[spec_df["polarity"] == pol]
        core = pspec[(pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"])]
        ext = pspec[pspec["quality_tier"].isin(EXTENDED_TIERS)]

        n_core = write_standard_msp_and_mgf_v013(
            core, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.mgf",
            pol_full,
        )
        n_ext = write_standard_msp_and_mgf_v013(
            ext, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.mgf",
            pol_full,
        )
        lib_counts[f"{pol}_Core_AHigh"] = n_core
        lib_counts[f"{pol}_Extended"] = n_ext
        print(f"  Exported {pol}: Core_AHigh={n_core} (MSP+MGF), Extended={n_ext} (MSP+MGF)", flush=True)

    n_q_msp = write_quarantine_msp(
        quar_specs,
        LIBS_DIR / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp",
    )
    lib_counts["Quarantine_RingingArtifacts_MSP"] = n_q_msp
    print(f"  Exported Quarantine_RingingArtifacts.msp: {n_q_msp} spectra", flush=True)

    summary = {
        "version": VERSION,
        "baseline_version": "v0.1.2",
        "build_mode": "end_to_end_reproducible_stage1_stage2",
        "counts": {
            "compounds": len(comp_df),
            "features": len(features_df),
            "features_pos": int((features_df["polarity"] == "Pos").sum()),
            "features_neg": int((features_df["polarity"] == "Neg").sum()),
            "primary_ms2_features": len(primary_df),
            "primary_ms2_pos": int((primary_df["polarity"] == "Pos").sum()),
            "primary_ms2_neg": int((primary_df["polarity"] == "Neg").sum()),
            "ms1_candidate_pool": len(cand_df),
            "ms1_candidate_pos": int((cand_df["polarity"] == "Pos").sum()),
            "ms1_candidate_neg": int((cand_df["polarity"] == "Neg").sum()),
            "spectra": len(spec_df),
            "quarantine_artifacts": len(quar_df),
        },
        "library_roles_features": features_df["library_role"].value_counts().to_dict(),
        "library_roles_compounds": comp_df["library_role"].value_counts().to_dict(),
        "candidate_substatus": cand_df["candidate_substatus"].value_counts().to_dict(),
        "actions_compounds": comp_df["recommended_action"].value_counts().to_dict(),
        "actions_features": features_df["recommended_action"].value_counts().to_dict(),
        "actions_spectra": spec_df["recommended_action"].value_counts().to_dict(),
        "spectra_tiers": spec_df["quality_tier"].value_counts().to_dict(),
        "spectra_by_instrument_core": (
            spec_df[core_mask].groupby(["polarity", "instrument", "acq_mode", "collision_energy"]).size().reset_index(name="n").to_dict("records")
        ),
        "confidence_tiers": features_df["confidence_tier"].value_counts().to_dict(),
        "quarantine_by_type": quar_df["artifact_type"].value_counts().to_dict(),
        "n_splash_features_quarantined": n_splash_caught,
        "n_splash_spectra_quarantined": n_splash_spec_quar,
        "n_general_dedup_merged": len(dedup_log),
        "n_1frag_demoted_from_core": n_1frag_demoted,
        "n_ms2_conflicts_flagged": n_conflicts,
        "n_endogenous_mimic_compounds": int(comp_df["is_endogenous_lipid_mimic"].sum()),
        "n_endogenous_mimic_features": int(features_df["is_endogenous_lipid_mimic"].sum()),
        "n_homologue_chains": int(comp_df[comp_df["homologue_series_id"] != ""]["homologue_series_id"].nunique()),
        "n_homologue_compounds": int((comp_df["homologue_series_id"] != "").sum()),
        "n_keller_ms1_hints": int((comp_df["keller2008_putative_note"] != "").sum()),
        "library_exports": lib_counts,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(REF_DB_ROOT / f"build_summary_{VERSION}.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\nLipidCAT {VERSION} build finished in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
