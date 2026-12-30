"""
Build Unified 4-Container LipidCAT Reference Database v0.2.0 (End-to-End Reproducible).

Integrates:
  - Eppendorf (v0.1.3 4-platform baseline rebuilt reproducibly via build_v0_1_3.py,
    preserving 100% of v0.1.3 LCAT_E_* feature/compound/spectrum IDs!)
  - Corning Glass (Phase 1C 2023 Bruker CSV cleaned library: Grade C / B3_UnverifiedPurity_2023CSV ONLY)
  - Fisherbrand (Phase 1A Exploris Apr 2026 + Phase 1B QE HF Jan 2026, Pos-only)
  - Axygen (Phase 1A Exploris Apr 2026 + Phase 1B QE HF Jan 2026, Pos-only)

Implements all user-approved v0.2.0 rules (A1-A4) and 3-dimension explicit schema (plan.md:53-56):
  - 7 normalized tables (SQLite + Parquet + CSV 100% parity, PRAGMA foreign_key_check=0):
      compounds, features, primary_ms2_features, ms1_candidate_pool, spectra,
      quarantine_artifacts, feature_container_evidence (+ library_metadata)
  - Standard matchms/pyteomics MSP + MGF exports with full header parity and per-spectrum RT.
"""

import ast
import importlib.util
import json
import math
import os
import re
import sqlite3
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey
from scipy.interpolate import interp1d

warnings.filterwarnings("ignore")

# ==============================================================================
# REPO-RELATIVE PATHS
# ==============================================================================
REPO_ROOT = Path(__file__).resolve().parents[2]
BUILD_V013_SCRIPT = REPO_ROOT / "pipeline" / "build_db" / "build_v0_1_3.py"
V1_INPUTS = REPO_ROOT / "processed_data" / "lipid_cat_eppendorf_v1" / "inputs"
SPLASH_CSV = V1_INPUTS / "splash_standards_all_adducts.csv"
SOLVENT_CSV = V1_INPUTS / "paper_solvent_contaminants_S1_S3.csv"

MC_ROOT = REPO_ROOT / "processed_data" / "exploration" / "04_v020_multicontainer"
EX_DIR = MC_ROOT / "exploris_fisher_axygen"
QE_DIR = MC_ROOT / "qehf_fisher_axygen"
CORN_DIR = MC_ROOT / "corning_glass"

DECOY_DIR = REPO_ROOT / "processed_data" / "exploration" / "03_pilot_feasibility" / "decoy_benchmark"
DECOY_POS_MSP = DECOY_DIR / "curated_biological_lipid_decoys_pos.msp"
DECOY_META_PQ = DECOY_DIR / "curated_biological_lipid_decoys_metadata.parquet"

REF_DB_ROOT = REPO_ROOT / "ref_db"
TABLES_DIR = REF_DB_ROOT / "tables"
LIBS_DIR = REF_DB_ROOT / "libraries"
VERSION = "v0.2.0"
SQLITE_PATH = REF_DB_ROOT / f"lipid_cat_{VERSION}.sqlite"

TABLES_DIR.mkdir(parents=True, exist_ok=True)
LIBS_DIR.mkdir(parents=True, exist_ok=True)

# ==============================================================================
# CONSTANTS & POLICY MAPS
# ==============================================================================
VALID_ACTIONS = {
    "WARN_QUANT_INTERFERENCE",
    "EXCLUDE_CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE",
}
ACTION_PRECEDENCE = {
    "WARN_QUANT_INTERFERENCE": 4,
    "EXCLUDE_CONFIRMED_EXOGENOUS": 3,
    "EXCLUDE_SOLVENT_BACKGROUND": 2,
    "EXCLUDE_UNANNOTATED_LEACHABLE": 1,
}
ACTION_TO_ENDO_STATUS = {
    "WARN_QUANT_INTERFERENCE": "CONFIRMED_ENDOGENOUS_MIMIC",
    "EXCLUDE_CONFIRMED_EXOGENOUS": "CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND": "SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE": "UNANNOTATED_LEACHABLE",
}
TIER_RANK = {
    "A_High": 6,
    "B1_Chimeric": 5,
    "B2_LowFrag": 4,
    "B5_SinglePlat_Gt1000Da": 3,
    "B3_UnverifiedPurity_2023CSV": 2,
    "B4_OffRT": 2,
    "C_LowSignal": 1,
}
TIER_TO_SPEC_QUALITY = {
    "A_High": "High",
    "B1_Chimeric": "Chimeric",
    "B2_LowFrag": "LowFrag",
    "B3_UnverifiedPurity_2023CSV": "UnverifiedPurity_2023CSV",
    "B4_OffRT": "OffRT",
    "B5_SinglePlat_Gt1000Da": "SinglePlat_Gt1000Da",
    "C_LowSignal": "LowSignal",
}
EXTENDED_TIERS = {
    "A_High",
    "B1_Chimeric",
    "B2_LowFrag",
    "B3_UnverifiedPurity_2023CSV",
    "B4_OffRT",
    "B5_SinglePlat_Gt1000Da",
}
GRADE_RANK = {"A": 4, "B": 3, "C": 2, "D": 1}
ROLE_RANK = {"PRIMARY_MS2_CORE": 3, "PRIMARY_MS2_EXTENDED": 2, "CANDIDATE_MS1_POOL": 1}
CONTAINER_ORDER = ["Eppendorf", "Fisher", "Axygen", "Corning"]

PRIMARY_M0_SPLASH_ADDUCTS = {
    "[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+", "[M-H2O+H]+",
    "[2M+H]+", "[2M+NH4]+", "[2M+Na]+",
    "[M-H]-", "[M+HCOO]-", "[M-CH3]-", "[2M-H]-", "[M+Cl]-", "[M+CH3COO]-",
}

# Exact IUPAC monoisotopic atomic/ion masses
M_H = 1.00782503223
M_C = 12.0
M_N = 14.00307400443
M_O = 15.99491461957
M_Na = 22.9897692820
M_K = 38.9637064864
E_MASS = 0.000548579909
H_ION = M_H - E_MASS
NH4_ION = M_N + 4 * M_H - E_MASS
NA_ION = M_Na - E_MASS
ACN_NH4_ION = (2 * M_C + 3 * M_H + M_N) + NH4_ION

# Known synthetic polymer false positives against biological lipid decoy library (must NOT auto-label WARN!)
KNOWN_SYNTHETIC_DECOY_FPS = [
    # (target_mz, ppm_tol, decoy_name_pattern, reason)
    (288.2897, 15.0, "sphinganine|sphingosine|c17", "Atmer 163 C12 N,N-bis(2-hydroxyethyl)alkylamine antistatic agent (isobaric with C17-Sphinganine)"),
    (316.3210, 15.0, "sphinganine|sphingosine|c19", "Atmer 163 C14 N,N-bis(2-hydroxyethyl)alkylamine antistatic agent"),
    (344.3523, 15.0, "sphinganine|sphingosine", "Atmer 163 C16 N,N-bis(2-hydroxyethyl)alkylamine antistatic agent"),
    (291.2319, 15.0, "androsterone|testosterone|steroid|etiocholanolone", "Synthetic plasticizer at m/z 291.232 (non-steroid MS2 coincidence with Androsterone)"),
    (273.1849, 15.0, "estradiol|estriol|estrone", "4-container phenolic/alkylphenol plastic leachable C18H24O2 (G0018/LCAT_E_POS_0478; non-hormone MS2 coincidence with Estradiol)"),
    (482.4568, 15.0, "ceramide", "Ethoxylated/propoxylated alkylamine surfactant (59.05/394.41/338.38 fragments, zero 264.269 sphingosine ion; NOT C12 Ceramide)"),
    (284.2948, 15.0, "sphinganine|sphingosine", "Alkylamine/fatty-amide C18H37NO isomer (isobaric with Sphinganine [M-H2O+H]+; NOT Sphinganine)"),
]


# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================
def clean_str(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return ""
    s = str(val).strip()
    if s.lower() in ("nan", "none", "null", "na", "n/a"):
        return ""
    return re.sub(r"\s+", " ", s)


def sort_containers(c_iterable):
    s = {clean_str(x) for x in c_iterable if clean_str(x)}
    ordered = [c for c in CONTAINER_ORDER if c in s]
    extras = sorted(s - set(CONTAINER_ORDER))
    return ";".join(ordered + extras)


def merge_semi(a, b):
    vals = []
    for src in (a, b):
        for tok in clean_str(src).split(";"):
            t = tok.strip()
            if t and t not in vals:
                vals.append(t)
    return ";".join(vals)


def rdkit_verify(smiles):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"Invalid SMILES: {smiles}"
    return float(Descriptors.ExactMolWt(mol)), rdMolDescriptors.CalcMolFormula(mol), MolToInchiKey(mol)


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


def sanitize_v020(peaks_raw, prec_mz, instrument="", min_rel=0.5, max_offset=2.0, min_sep_da=0.0205):
    """
    Unified v0.2.0 zero-artifact sanitizer for ALL 4 platforms & 4 containers:
    - Unified Exploris RF226 notch [226.50, 226.92]
    - Unified QE HF RF doublet notch [305.090, 305.130]
    - Strict cap m <= prec_mz + 2.0 Da
    - Base peak = 100.0, filter rel >= 0.5%, greedy <20.5 mDa de-split, ascending m/z
    """
    pts = parse_peaks_raw(peaks_raw)
    if not pts:
        return []
    arr = np.asarray(pts, dtype=np.float64)
    mask = (arr[:, 0] <= prec_mz + max_offset) & (arr[:, 1] > 0)
    if "Exploris" in instrument:
        mask &= ~((arr[:, 0] >= 226.50) & (arr[:, 0] <= 226.92))
    if "QExactive" in instrument:
        mask &= ~((arr[:, 0] >= 305.090) & (arr[:, 0] <= 305.130))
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


def spectrum_qc_metrics(peaks, prec_mz):
    """Compute v0.2.0 peak-level QC metrics on sanitized peaks."""
    if not peaks:
        return {"n_peaks": 0, "n_np5": 0, "prec_frac": 1.0, "prec_iso_frac": 1.0, "fmd": 0, "is_59_dom": False}
    tot = sum(i for _, i in peaks)
    in_iso = lambda m: (-0.5 <= (m - prec_mz) <= 2.5)
    in_prec = lambda m: (abs(m - prec_mz) <= 0.5)
    prec_int = sum(i for m, i in peaks if in_prec(m))
    iso_int = sum(i for m, i in peaks if in_iso(m))
    n_np5 = sum(1 for m, i in peaks if (not in_iso(m)) and i >= 5.0)
    fmd = sum(
        1 for m, i in peaks
        if (not in_iso(m)) and m < 300.0 and i >= 15.0 and (0.35 <= (m - math.floor(m)) <= 0.85)
    )
    i59 = sum(i for m, i in peaks if abs(m - 59.0609) <= 0.02)
    other5 = sum(1 for m, i in peaks if (not in_iso(m)) and abs(m - 59.0609) > 0.02 and i >= 5.0)
    is_59 = (tot > 0) and (i59 / tot >= 0.50) and (other5 < 2)
    return {
        "n_peaks": len(peaks),
        "n_np5": n_np5,
        "prec_frac": round(prec_int / tot, 4) if tot > 0 else 1.0,
        "prec_iso_frac": round(iso_int / tot, 4) if tot > 0 else 1.0,
        "fmd": fmd,
        "is_59_dom": is_59,
    }


def cosine_noprec(p1, p2, prec_mz, min_mz=50.0, tol=0.02):
    """Greedy 1-to-1 non-precursor cosine similarity; returns (cos, n_matched, na, nb)."""
    def prep(p):
        arr = np.array(
            [[m, i] for m, i in p if m >= min_mz and not (-0.5 <= (m - prec_mz) <= 2.5)],
            dtype=np.float64,
        )
        return arr

    a, b = prep(p1), prep(p2)
    na, nb = len(a), len(b)
    if na == 0 or nb == 0:
        return np.nan, 0, na, nb
    pairs = []
    for i in range(na):
        for j in range(nb):
            if abs(a[i, 0] - b[j, 0]) <= tol:
                pairs.append((float(a[i, 1] * b[j, 1]), i, j))
    if not pairs:
        return 0.0, 0, na, nb
    pairs.sort(reverse=True)
    ua, ub, dot, nm = set(), set(), 0.0, 0
    for prod, i, j in pairs:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            dot += prod
            nm += 1
    denom = float(np.linalg.norm(a[:, 1]) * np.linalg.norm(b[:, 1]))
    return (dot / denom if denom > 0 else 0.0), nm, na, nb


def fast_mz_rt_index(mzs, rts):
    order = np.argsort(mzs)
    return order, mzs[order], rts[order]


def query_mz_rt(q_mz, q_rt, index_tuple, ppm=10.0, drt=0.40):
    order, ms, rs = index_tuple
    tol = q_mz * ppm * 1e-6
    lo = int(np.searchsorted(ms, q_mz - tol, side="left"))
    hi = int(np.searchsorted(ms, q_mz + tol, side="right"))
    if hi <= lo:
        return np.empty(0, dtype=int)
    sl_r = rs[lo:hi]
    ok = np.abs(sl_r - q_rt) <= drt
    return order[lo:hi][ok] if np.any(ok) else np.empty(0, dtype=int)


def load_pos_decoy_library():
    """Load curated 7,675-spectrum open-license biological Pos lipid decoy MSP into fast m/z-sorted structure."""
    meta_df = pd.read_parquet(DECOY_META_PQ)
    meta_map = meta_df.set_index("decoy_id").to_dict("index")
    records = []
    cur_id, cur_name, cur_mz, cur_pks = "", "", np.nan, []
    in_peaks = False

    def flush():
        if cur_id and np.isfinite(cur_mz) and cur_pks:
            m = meta_map.get(cur_id, {})
            records.append({
                "decoy_id": cur_id,
                "name": clean_str(m.get("name", cur_name)),
                "lipid_group": clean_str(m.get("lipid_group", "")),
                "ontology": clean_str(m.get("ontology", "")),
                "adduct": clean_str(m.get("adduct", "")),
                "formula": clean_str(m.get("formula", "")),
                "inchikey": clean_str(m.get("inchikey", "")),
                "precursor_mz": float(cur_mz),
                "peaks": cur_pks.copy(),
            })

    with open(DECOY_POS_MSP, "r", encoding="utf-8", errors="replace") as f:
        for raw_ln in f:
            ln = raw_ln.strip()
            if not ln:
                flush()
                cur_id, cur_name, cur_mz, cur_pks, in_peaks = "", "", np.nan, [], False
                continue
            if in_peaks:
                parts = ln.split()
                if len(parts) >= 2:
                    try:
                        cur_pks.append((float(parts[0]), float(parts[1])))
                    except ValueError:
                        pass
                continue
            if ln.startswith("NAME:"):
                val = ln[5:].strip()
                toks = [x.strip() for x in val.split("|", 1)]
                cur_id = toks[0]
                cur_name = toks[1] if len(toks) > 1 else toks[0]
            elif ln.startswith("PRECURSORMZ:"):
                cur_mz = float(ln.split(":", 1)[1].strip())
            elif ln.startswith("Num Peaks:"):
                in_peaks = True
    flush()
    records.sort(key=lambda r: r["precursor_mz"])
    mzs = np.array([r["precursor_mz"] for r in records], dtype=np.float64)
    return records, mzs


def screen_spectra_vs_decoys(spec_list, prec_mz, decoy_records, decoy_mzs, ppm=10.0):
    """Screen a candidate feature's spectra against biological lipid decoys (±10 ppm, >=2 matched non-prec peaks)."""
    tol = prec_mz * ppm * 1e-6
    lo = int(np.searchsorted(decoy_mzs, prec_mz - tol, side="left"))
    hi = int(np.searchsorted(decoy_mzs, prec_mz + tol, side="right"))
    if hi <= lo:
        return None
    best_hit = None
    best_score = -1.0
    for idx in range(lo, hi):
        dec = decoy_records[idx]
        for sp in spec_list:
            pks = sp["peaks"]
            c85, nm85, _, _ = cosine_noprec(pks, dec["peaks"], prec_mz, min_mz=85.0, tol=0.02)
            c50, nm50, _, _ = cosine_noprec(pks, dec["peaks"], prec_mz, min_mz=50.0, tol=0.02)
            hit85 = pd.notna(c85) and c85 >= 0.70 and nm85 >= 2
            hit50 = pd.notna(c50) and c50 >= 0.75 and nm50 >= 2
            if hit85 or hit50:
                sc = max(c85 if hit85 else 0.0, c50 if hit50 else 0.0)
                if sc > best_score:
                    best_score = sc
                    best_hit = {
                        "decoy_id": dec["decoy_id"],
                        "decoy_name": dec["name"],
                        "lipid_group": dec["lipid_group"],
                        "ontology": dec["ontology"],
                        "decoy_adduct": dec["adduct"],
                        "decoy_formula": dec["formula"],
                        "cos85": round(float(c85), 4) if pd.notna(c85) else None,
                        "nm85": int(nm85),
                        "cos50": round(float(c50), 4) if pd.notna(c50) else None,
                        "nm50": int(nm50),
                        "score": round(float(sc), 4),
                    }
    return best_hit


def classify_lipid_prescreen_hit(prec_mz, hit, qehf_fc, ex_fc, in_qehf_enr):
    """
    Classify a proactive biological lipid prescreen hit into:
      - FALSE_POSITIVE_SYNTHETIC (keep as leachable, e.g., Atmer 163 / 291.232)
      - EXCLUDE_PLASMA_CARRYOVER (unsaturated TG/DG lacking QE HF FC>=3 enrichment)
      - PROMOTE_WARN_ENDOGENOUS (genuine multi-platform enriched endogenous lipid mimic)
    """
    dname_l = hit["decoy_name"].lower()
    lgrp_l = hit["lipid_group"].lower()
    # 1. Known synthetic polymer additive false positives
    for fp_mz, fp_ppm, pat, reason in KNOWN_SYNTHETIC_DECOY_FPS:
        if abs(prec_mz - fp_mz) / fp_mz * 1e6 <= fp_ppm and re.search(pat, dname_l):
            return "FALSE_POSITIVE_SYNTHETIC", reason

    # 2. Check if unsaturated TG / DG (Regime B human-plasma carryover when not QE HF enriched!)
    is_tg_or_dg = bool(
        re.search(r"\b(tg|dg|triacylglycerol|diacylglycerol|triglyceride|diglyceride)\b", dname_l)
        or "glycerolipid" in lgrp_l
        or "triradylglycerol" in hit["ontology"].lower()
        or "diradylglycerol" in hit["ontology"].lower()
    )
    is_sat_tg = bool(re.search(r"\btg[\s\(]*\d+:0\b|tripalmitin|tristearin|trimyristin", dname_l))
    is_unsat_tg_dg = is_tg_or_dg and (not is_sat_tg) and bool(
        re.search(r":[1-9]|oleoyl|linoleoyl|palmitoleoyl|arachidonoyl|diolein|triolein|\bdg\b", dname_l)
    )
    qe_enriched = bool(in_qehf_enr) or (pd.notna(qehf_fc) and float(qehf_fc) >= 3.0)
    if is_unsat_tg_dg and not qe_enriched:
        return "EXCLUDE_PLASMA_CARRYOVER", f"Unsaturated TG/DG plasma carryover ({hit['decoy_name']}) lacking QE HF FC>=3 enrichment"
    if is_tg_or_dg and (not is_sat_tg) and (not qe_enriched):
        return "EXCLUDE_PLASMA_CARRYOVER", f"Single-platform Exploris glycerolipid ({hit['decoy_name']}) lacking QE HF FC>=3 enrichment"

    # 3. Genuine multi-platform enriched endogenous mimic (saturated TG, FA, NAH, MG, or QE+EX enriched lipid)
    if qe_enriched and (pd.isna(ex_fc) or float(ex_fc) >= 3.0):
        return "PROMOTE_WARN_ENDOGENOUS", f"Multi-platform enriched endogenous lipid mimic matching {hit['decoy_name']} ({hit['lipid_group']}, cos={hit['score']})"

    # Single-platform >1000 Da or unconfirmed biological lipid hit -> exclude conservatively rather than labeling EXCLUDE_UNANNOTATED_LEACHABLE
    return "EXCLUDE_PLASMA_CARRYOVER", f"Unconfirmed single-platform biological lipid match ({hit['decoy_name']}, cos={hit['score']}); excluded conservatively"


# ==============================================================================
# STAGE 0: REPRODUCIBLE v0.1.3 EPPENDORF BASELINE IN TEMPORARY DIRECTORY
# ==============================================================================
def build_v013_baseline_in_memory():
    """Run build_v0_1_3.py into a temp directory to guarantee 100% reproducible, zero-drift LCAT_E_* IDs."""
    print("\n--- Stage 0: Rebuilding v0.1.3 Eppendorf baseline reproducibly (preserving 100% LCAT_E_* IDs) ---", flush=True)
    spec = importlib.util.spec_from_file_location("build_v0_1_3_mod", str(BUILD_V013_SCRIPT))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    with tempfile.TemporaryDirectory(prefix="lipidcat_v013_base_") as tmp:
        tmp_p = Path(tmp)
        mod.REF_DB_ROOT = tmp_p
        mod.TABLES_DIR = tmp_p / "tables"
        mod.LIBS_DIR = tmp_p / "libraries"
        mod.SQLITE_PATH = tmp_p / "lipid_cat_v0.1.3.sqlite"
        mod.TABLES_DIR.mkdir(parents=True, exist_ok=True)
        mod.LIBS_DIR.mkdir(parents=True, exist_ok=True)
        mod.main()

        comp_df = pd.read_parquet(mod.TABLES_DIR / "compounds.parquet")
        feat_df = pd.read_parquet(mod.TABLES_DIR / "features.parquet")
        spec_df = pd.read_parquet(mod.TABLES_DIR / "spectra.parquet")
        quar_df = pd.read_parquet(mod.TABLES_DIR / "quarantine_artifacts.parquet")
        qmsp_txt = (mod.LIBS_DIR / "LipidCAT_v0.1.3_Quarantine_RingingArtifacts.msp").read_text(encoding="utf-8")

    # Defensively sanitize v0.1.3 spectra with unified v0.2.0 RF226 [226.50, 226.92] & QE305 notch
    n_recleaned = 0
    for idx in spec_df.index:
        inst = clean_str(spec_df.at[idx, "instrument"])
        if "Exploris" in inst or "QExactive" in inst:
            pmz = float(spec_df.at[idx, "precursor_mz"])
            old_pks = json.loads(spec_df.at[idx, "peaks_json"])
            new_pks = sanitize_v020(old_pks, pmz, instrument=inst)
            if new_pks and len(new_pks) != len(old_pks):
                n_recleaned += 1
                qc = spectrum_qc_metrics(new_pks, pmz)
                spec_df.at[idx, "peaks_json"] = json.dumps(new_pks)
                spec_df.at[idx, "n_peaks"] = qc["n_peaks"]
                spec_df.at[idx, "n_non_prec_gt5pct"] = qc["n_np5"]
    print(f"Stage 0 complete: compounds={len(comp_df)}, features={len(feat_df)}, spectra={len(spec_df)}, quar={len(quar_df)} (defensively recleaned={n_recleaned})", flush=True)
    return comp_df, feat_df, spec_df, quar_df, qmsp_txt


# ==============================================================================
# MSP & MGF EXPORTERS (v0.2.0 FULL 3-DIM + CONTAINER PARITY)
# ==============================================================================
def write_standard_msp_and_mgf_v020(spec_df, feat_map, comp_map, msp_path, mgf_path, polarity):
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
            endo_status = clean_str(f["endogenous_analogue_status"])
            role = clean_str(f["library_role"])
            qgrade = clean_str(f["quality_grade"])
            squal = clean_str(s["spec_quality"])
            in_pap = "True" if bool(f["in_original_paper"]) else "False"
            containers = clean_str(f["containers_list"])
            is_xc = "True" if bool(f["is_cross_container"]) else "False"
            mimic = "True" if bool(f["is_endogenous_lipid_mimic"]) else "False"
            solv_ov = "True" if bool(f.get("solvent_overlap_flag", False)) else "False"
            tier = clean_str(s["quality_tier"])
            inst = clean_str(s["instrument"])
            inst_type = clean_str(s["analyzer_type"])
            ce = clean_str(s["collision_energy"])
            acq = clean_str(s["acq_mode"])
            hom_id = clean_str(c["homologue_series_id"])
            keller_hint = clean_str(c.get("keller2008_putative_note", "")).replace(";", ",")

            meta_kv = [
                ("LCAT_SPEC", s["spectrum_id"]),
                ("LCAT_FEAT", fid),
                ("LCAT_CMP", cid),
                ("VERSION", VERSION),
                ("LIBRARY_ROLE", role),
                ("QUALITY_GRADE", qgrade),
                ("SPEC_QUALITY", squal),
                ("QUALITY", tier),
                ("IN_ORIGINAL_PAPER", in_pap),
                ("CONTAINERS", containers),
                ("IS_CROSS_CONTAINER", is_xc),
                ("ENDOGENOUS_STATUS", endo_status),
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
            if bool(s.get("rt_extrapolated_gt25m", False)):
                meta_kv.append(("RT_EXTRAPOLATED_GT25M", "True"))
            if hom_id:
                meta_kv.append(("HOMOLOGUE", hom_id))
            if bool(s.get("ms2_conflict_flag", False)):
                meta_kv.append(("MS2_CONFLICT", "True"))
            if keller_hint:
                meta_kv.append(("KELLER2008_MS1_HINT", keller_hint))

            # Escape any ';' inside values as ',' so MSP COMMENT ';' key=val delimiter never splits multi-value fields!
            meta_kv = [(k, str(v).replace(";", ",")) for k, v in meta_kv]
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

            # ---- MGF (100% header parity with MSP!) ----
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


# ==============================================================================
# MAIN v0.2.0 BUILDER
# ==============================================================================
def main():
    t0 = time.time()
    print(f"=== Building LipidCAT Multi-Container Reference Database {VERSION} ===", flush=True)

    # ------------------------------------------------------------------
    # STAGE 0: Build exact v0.1.3 Eppendorf baseline
    # ------------------------------------------------------------------
    comp_df, feat_df, spec_df, quar_df, qmsp_v013_txt = build_v013_baseline_in_memory()

    # Load decontamination & biological decoy libraries
    splash_df = pd.read_csv(SPLASH_CSV)
    solv_df = pd.read_csv(SOLVENT_CSV)
    decoy_records, decoy_mzs = load_pos_decoy_library()
    print(f"Loaded SPLASH={len(splash_df)}, SI1 solvents={len(solv_df)}, Pos lipid decoys={len(decoy_records)}", flush=True)

    # Load refitted Exploris Apr 2026 -> Dionex RT curve
    rt_map_df = pd.read_csv(EX_DIR / "exploris_2026_rt_mapping.csv")
    f_ex26_to_dionex = interp1d(
        rt_map_df["exploris2026_rt_min"].values,
        rt_map_df["pred_dionex_rt_min"].values,
        bounds_error=False,
        fill_value="extrapolate",
    )
    f_dionex_to_ex26 = interp1d(
        rt_map_df["pred_dionex_rt_min"].values,
        rt_map_df["exploris2026_rt_min"].values,
        bounds_error=False,
        fill_value="extrapolate",
    )

    def map_ex26_rt(ex_rt):
        val = float(f_ex26_to_dionex(float(ex_rt)))
        return round(max(0.0, val), 3)

    # Convert baseline tables to mutable lists/dicts for clean deterministic extension
    comp_records = {}
    for _, r in comp_df.iterrows():
        d = r.to_dict()
        d["in_original_paper"] = bool(clean_str(d.get("paper_ids", "")))
        d["paper_containers"] = "Eppendorf" if d["in_original_paper"] else ""
        d["containers_list"] = "Eppendorf"
        d["n_containers"] = 1
        d["is_cross_container"] = False
        d["quality_grade"] = "D"  # recomputed cleanly in Stage 5
        d["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[d["recommended_action"]]
        comp_records[d["compound_id"]] = d

    feat_records = {}
    for _, r in feat_df.iterrows():
        d = r.to_dict()
        fid = d["feature_id"]
        d["legacy_v013_feature_id"] = fid
        d["in_original_paper"] = bool(clean_str(d.get("paper_id", "")))
        d["paper_containers"] = "Eppendorf" if d["in_original_paper"] else ""
        d["containers_list"] = "Eppendorf"
        d["n_containers"] = 1
        d["is_cross_container"] = False
        d["quality_grade"] = "D"  # recomputed cleanly in Stage 5
        d["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[d["recommended_action"]]
        feat_records[fid] = d

    spec_records = []
    for _, r in spec_df.iterrows():
        d = r.to_dict()
        d["spec_quality"] = TIER_TO_SPEC_QUALITY.get(d["quality_tier"], "LowSignal")
        d["containers_list"] = "Eppendorf"
        d["rt_extrapolated_gt25m"] = False
        spec_records.append(d)

    quar_records = [r.to_dict() for _, r in quar_df.iterrows()]

    # Optional lookup of measured same-day blank fold-changes for Eppendorf features
    # (QE-HF same-day blank preferred, then Bruker Pos / Agilent Neg same-day blank, >= 2x)
    def _load_epp_blank_fc_lookup():
        ep_root = REPO_ROOT / "processed_data" / "exploration"
        paths = {
            "np": ep_root / "02_multi_inst_eppendorf/audit/newly_discovered_pos_ge3_platforms.csv",
            "nn": ep_root / "02_multi_inst_eppendorf/audit/newly_discovered_neg_ge3_platforms.csv",
            "qep": ep_root / "02_multi_inst_eppendorf/qehf/stageB_full/qehf_pos_aligned_ms1.parquet",
            "qen": ep_root / "02_multi_inst_eppendorf/qehf/stageB_full/qehf_neg_aligned_ms1.parquet",
            "br": ep_root / "01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet",
            "agn": ep_root / "02_multi_inst_eppendorf/agilent/step2_ms1/agilent_neg_aligned_ms1.parquet",
        }
        if not all(p.exists() for p in paths.values()):
            return None

        def _prep(df, mz_c, rt_c, fc_cs):
            s = df[[mz_c, rt_c] + fc_cs].copy()
            s["_fc"] = s[fc_cs].max(axis=1, skipna=True)
            s = s[s["_fc"].notna() & (s["_fc"] > 0)].sort_values(mz_c).reset_index(drop=True)
            return s[mz_c].values, s[rt_c].values, s["_fc"].values

        def _prep_new(df, rt_c, c1, c2):
            s = df[["mz", rt_c, c1, c2]].copy().sort_values("mz").reset_index(drop=True)
            return s["mz"].values, s[rt_c].values, s[c1].values, s[c2].values

        return {
            "np": _prep_new(pd.read_csv(paths["np"]), "bruker_rt", "qehf_max_fc", "bruker_fc_e27"),
            "nn": _prep_new(pd.read_csv(paths["nn"]), "qehf_rt", "qehf_max_fc", "agilent_fc_e27"),
            "qep": _prep(pd.read_parquet(paths["qep"]), "mz", "rt_min", ["max_fc_vs_blk"]),
            "qen": _prep(pd.read_parquet(paths["qen"]), "mz", "rt_min", ["max_fc_vs_blk"]),
            "br": _prep(pd.read_parquet(paths["br"]), "mz", "rt_min", ["FC_E27_4uL_vs_Blk", "FC_E30_4uL_vs_Blk", "FC_E27n30_vs_Blk"]),
            "agn": _prep(pd.read_parquet(paths["agn"]), "mz", "rt_min", ["FC_E27_vs_SameDayMar12Blk", "FC_E30_vs_SameDayMar12Blk"]),
        }

    def _lookup_epp_fc(epp_idx, f):
        if epp_idx is None:
            return np.nan
        pol = clean_str(f["polarity"])
        mz = float(f["canonical_mz"])
        crt = float(f["canonical_rt_dionex_min"])
        rt_qe = float(f["rt_qehf_min"]) if pd.notna(f.get("rt_qehf_min")) else crt
        rt_br = float(f["rt_bruker_min"]) if pd.notna(f.get("rt_bruker_min")) else crt
        rt_ag = float(f["rt_agilent_min"]) if pd.notna(f.get("rt_agilent_min")) else np.nan
        is_paper = bool(clean_str(f.get("paper_id")))

        def _scan_new(idx, rt, ppm=18.0, rt_tol=0.50):
            mzs, rts, fc1, fc2 = idx
            tol = mz * ppm * 1e-6
            lo, hi = np.searchsorted(mzs, mz - tol, "left"), np.searchsorted(mzs, mz + tol, "right")
            best = (1e9, np.nan, np.nan)
            for k in range(lo, hi):
                drt = abs(rts[k] - rt)
                if drt <= rt_tol:
                    sc = drt * 20.0 + abs(mzs[k] - mz) / mz * 1e6
                    if sc < best[0]:
                        best = (sc, fc1[k], fc2[k])
            return best[1], best[2]

        def _scan_ms1(idx, rt, ppm=15.0, rt_tol=0.50):
            if pd.isna(rt):
                return np.nan
            mzs, rts, fcs = idx
            tol = mz * ppm * 1e-6
            lo, hi = np.searchsorted(mzs, mz - tol, "left"), np.searchsorted(mzs, mz + tol, "right")
            best_sc, best_fc = 1e9, np.nan
            for k in range(lo, hi):
                drt = abs(rts[k] - rt)
                if drt <= rt_tol:
                    sc = drt * 20.0 + abs(mzs[k] - mz) / mz * 1e6
                    if sc < best_sc:
                        best_sc, best_fc = sc, fcs[k]
            return best_fc

        fc_qe_a, fc_alt_a = (np.nan, np.nan)
        if not is_paper:
            fc_qe_a, fc_alt_a = _scan_new(epp_idx["np"] if pol == "Pos" else epp_idx["nn"], rt_br if pol == "Pos" else rt_qe)
        fc_qe_m = _scan_ms1(epp_idx["qep"] if pol == "Pos" else epp_idx["qen"], rt_qe)
        fc_br_m = _scan_ms1(epp_idx["br"], rt_br) if pol == "Pos" else np.nan
        fc_ag_m = _scan_ms1(epp_idx["agn"], rt_ag, 15.0, 0.60) if pol == "Neg" else np.nan

        fc_qe = fc_qe_a if pd.notna(fc_qe_a) else fc_qe_m
        fc_alt = fc_alt_a if pd.notna(fc_alt_a) else (fc_br_m if pol == "Pos" else fc_ag_m)
        for cand in (fc_qe, fc_alt, fc_qe_m, fc_br_m if pol == "Pos" else fc_ag_m):
            if pd.notna(cand) and float(cand) >= 2.0:
                return round(float(cand), 2)
        return np.nan

    epp_fc_idx = _load_epp_blank_fc_lookup()

    # Track per-container evidence rows: keyed by (feature_id, container)
    fce_map = {}
    for fid, f in feat_records.items():
        has_ms2 = int(f["n_spectra_extended"]) > 0
        # Best grade in Eppendorf computed cleanly later; seed metadata here
        fce_map[(fid, "Eppendorf")] = {
            "feature_id": fid,
            "container": "Eppendorf",
            "in_container_paper": bool(clean_str(f["paper_id"])),
            "container_paper_id": clean_str(f["paper_id"]),
            "n_platforms_in_container": int(f["n_platforms_detected"]),
            "platforms_in_container": clean_str(f["platforms_list"]),
            "blank_fc": _lookup_epp_fc(epp_fc_idx, f),
            "n_replicates": int(f["n_platforms_detected"]),
            "blank_coverage": clean_str(f["blank_evidence_tier"]),
            "has_ms2": has_ms2,
            "best_ms2_grade_in_container": "D",
        }

    # Deterministic ID allocators for NEW multi-container entities (never altering LCAT_E_* IDs!)
    next_id = {"mc_pos": 0, "mc_neg": 0, "mc_cmp": 0, "mc_spec": 0, "quar": len(quar_records)}

    def alloc_feat_id(pol):
        if pol == "Pos":
            next_id["mc_pos"] += 1
            return f"LCAT_MC_POS_{next_id['mc_pos']:04d}"
        next_id["mc_neg"] += 1
        return f"LCAT_MC_NEG_{next_id['mc_neg']:04d}"

    def alloc_cmp_id():
        next_id["mc_cmp"] += 1
        return f"LCAT_MC_CMP_{next_id['mc_cmp']:04d}"

    def alloc_spec_id():
        next_id["mc_spec"] += 1
        return f"LCAT_MC_SPEC_{next_id['mc_spec']:05d}"

    def alloc_quar_id():
        next_id["quar"] += 1
        return f"LCAT_Q_{next_id['quar']:03d}"

    # ------------------------------------------------------------------
    # STAGE 1: Immediate Curated Action & Annotation Upgrades on v0.1.3
    # ------------------------------------------------------------------
    print("\n--- Stage 1: Upgrading shared v0.1.3 saturated TGs (46:0-54:0) & DBP/MBP ---", flush=True)
    dbp_m, dbp_form, dbp_ik = rdkit_verify("CCCCOC(=O)c1ccccc1C(=O)OCCCC")
    mbp_m, mbp_form, mbp_ik = rdkit_verify("CCCCOC(=O)c1ccccc1C(=O)O")
    tg54_smi = "CCCCCCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCCCCCCCCCCCC)OC(=O)CCCCCCCCCCCCCCCCC"
    tg54_m, tg54_form, tg54_ik = rdkit_verify(tg54_smi)
    palm_smi = "CCCCCCCCCCCCCCCC(=O)N"
    palm_m, palm_form, palm_ik = rdkit_verify(palm_smi)
    stear_smi = "CCCCCCCCCCCCCCCCCC(=O)O"
    stear_m, stear_form, stear_ik = rdkit_verify(stear_smi)

    curated_v013_upgrades = {
        "LCAT_E_CMP_1014": {
            "structural_name": "TG 46:0 (saturated triacylglycerol mimic)",
            "formula": "C49H94O6", "smiles": "", "inchikey": "",
            "chemical_class": "Triacylglycerol (endogenous lipid mimic)",
            "annotation_level": "Audit_v0.2.0_MS2_DAG_Confirmed",
            "is_endogenous_lipid_mimic": True,
            "recommended_action": "WARN_QUANT_INTERFERENCE",
            "adduct_fixes": {"LCAT_E_POS_0774": "[M+NH4]+", "LCAT_E_POS_1227": "[M+Na]+"},
        },
        "LCAT_E_CMP_1029": {
            "structural_name": "TG 48:0 (16:0/16:0/16:0 + 14:0_16:0_18:0)",
            "formula": "C51H98O6", "smiles": "", "inchikey": "",
            "chemical_class": "Triacylglycerol (endogenous lipid mimic)",
            "annotation_level": "Audit_v0.2.0_MS2_DAG_Confirmed",
            "is_endogenous_lipid_mimic": True,
            "recommended_action": "WARN_QUANT_INTERFERENCE",
            "adduct_fixes": {"LCAT_E_POS_0660": "[M+NH4]+", "LCAT_E_POS_1112": "[M+Na]+"},
        },
        "LCAT_E_CMP_1036": {
            "structural_name": "TG 50:0 (16:0_16:0_18:0)",
            "formula": "C53H102O6", "smiles": "", "inchikey": "",
            "chemical_class": "Triacylglycerol (endogenous lipid mimic)",
            "annotation_level": "Audit_v0.2.0_MS2_DAG_Confirmed",
            "is_endogenous_lipid_mimic": True,
            "recommended_action": "WARN_QUANT_INTERFERENCE",
            "adduct_fixes": {"LCAT_E_POS_1229": "[M+Na]+"},
        },
        "LCAT_E_CMP_1042": {
            "structural_name": "TG 52:0 (16:0_18:0_18:0)",
            "formula": "C55H106O6", "smiles": "", "inchikey": "",
            "chemical_class": "Triacylglycerol (endogenous lipid mimic)",
            "annotation_level": "Audit_v0.2.0_MS2_DAG_Confirmed",
            "is_endogenous_lipid_mimic": True,
            "recommended_action": "WARN_QUANT_INTERFERENCE",
            "adduct_fixes": {"LCAT_E_POS_0625": "[M+NH4]+", "LCAT_E_POS_0981": "[M+Na]+"},
        },
        "LCAT_E_CMP_1046": {
            "structural_name": "TG 54:0 (18:0/18:0/18:0; Tristearin)",
            "formula": tg54_form, "smiles": tg54_smi, "inchikey": tg54_ik,
            "chemical_class": "Triacylglycerol (endogenous lipid mimic)",
            "annotation_level": "Audit_v0.2.0_MS2_DAG_Confirmed",
            "is_endogenous_lipid_mimic": True,
            "recommended_action": "WARN_QUANT_INTERFERENCE",
            "adduct_fixes": {"LCAT_E_POS_0637": "[M+NH4]+", "LCAT_E_POS_1141": "[M+Na]+"},
        },
        "LCAT_E_CMP_0308": {
            "structural_name": "Dibutyl phthalate",
            "formula": dbp_form, "smiles": "CCCCOC(=O)c1ccccc1C(=O)OCCCC", "inchikey": dbp_ik,
            "chemical_class": "Phthalate plasticizer",
            "annotation_level": "Audit_v0.2.0_MS2_Confirmed",
            "is_endogenous_lipid_mimic": False,
            "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
            "adduct_fixes": {
                "LCAT_E_POS_0250": "[M+H]+",
                "LCAT_E_POS_0201": "[M+Na]+",
                "LCAT_E_POS_0340": "[M+K]+",
                "LCAT_E_POS_0721": "[M+ACN+NH4]+",
                "LCAT_E_POS_0245": "[2M+Na]+",
            },
        },
        "LCAT_E_CMP_0311": {
            "structural_name": "Monobutyl phthalate (DBP in-source fragment)",
            "formula": mbp_form, "smiles": "CCCCOC(=O)c1ccccc1C(=O)O", "inchikey": mbp_ik,
            "chemical_class": "Phthalate plasticizer",
            "annotation_level": "Audit_v0.2.0_MS2_Confirmed",
            "is_endogenous_lipid_mimic": False,
            "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
            "adduct_fixes": {
                "LCAT_E_POS_0787": "[M+H]+",
                "LCAT_E_POS_0230": "[M-H2O+H]+",
            },
        },
    }
    for cid, upg in curated_v013_upgrades.items():
        assert cid in comp_records, f"Missing expected v0.1.3 compound {cid}"
        c = comp_records[cid]
        for k in ("structural_name", "formula", "smiles", "inchikey", "chemical_class", "annotation_level", "is_endogenous_lipid_mimic", "recommended_action"):
            c[k] = upg[k]
        c["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[upg["recommended_action"]]
        for fid, add_fix in upg["adduct_fixes"].items():
            assert fid in feat_records, f"Missing expected v0.1.3 feature {fid}"
            feat_records[fid]["adduct"] = add_fix
            feat_records[fid]["is_endogenous_lipid_mimic"] = upg["is_endogenous_lipid_mimic"]
            feat_records[fid]["recommended_action"] = upg["recommended_action"]
            feat_records[fid]["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[upg["recommended_action"]]

    # ------------------------------------------------------------------
    # STAGE 2: Integrate Phase 1C Corning Glass
    # ------------------------------------------------------------------
    print("\n--- Stage 2: Integrating Phase 1C Corning Glass (55 UBQ + 62 MS2 + 2 rescued B3) ---", flush=True)
    corn_aud = pd.read_csv(CORN_DIR / "corning_55_ubq_cross_container_audit.csv")
    corn_ms2 = pd.read_parquet(CORN_DIR / "corning_2023_cleaned_ms2.parquet")
    corn_extra = pd.read_csv(CORN_DIR / "corning_raw_extra_scans_cleaned.csv")

    # Map Corning known series -> existing upgraded Eppendorf compounds where identical
    corning_series_to_cmp = {
        "TG_50_0_RT22.1m": "LCAT_E_CMP_1036",
        "TG_52_0_RT22.5m": "LCAT_E_CMP_1042",
        "TG_54_0_RT22.8m": "LCAT_E_CMP_1046",
        "DBP_RT3.3m": "LCAT_E_CMP_0308",
    }
    corning_new_series_cmp = {}  # series_group -> new LCAT_MC_CMP_XXXX (for multi-adduct non-formate groups)
    n_corn_merged, n_corn_added, n_corn_quar, n_corn_specs = 0, 0, 0, 0

    for _, cr in corn_aud.iterrows():
        crow_id = clean_str(cr["corning_row_id"])
        cid_paper = clean_str(cr["corning_id"])
        pol = clean_str(cr["polarity"])
        mz = float(cr["target_mz"])
        rt = float(cr["paper_rt_min"])
        disp = clean_str(cr["recommended_v020_disposition"])

        if disp == "QUARANTINE_BRUKER_RINGING_GHOST":
            quar_records.append({
                "artifact_id": alloc_quar_id(),
                "artifact_type": "bruker_qtof_ringing_ghost",
                "polarity": pol,
                "mz": round(mz, 5),
                "rt_dionex_min": round(rt, 3),
                "paper_id": cid_paper,
                "name": f"Corning DBP late-lobe ringing ghost ({cid_paper})",
                "adduct": clean_str(cr["verified_adduct"]),
                "reason": clean_str(cr["ringing_audit_note"]),
                "source": "Corning_2023_UBQ_TableS12",
            })
            n_corn_quar += 1
            continue

        c_specs_sub = corn_ms2[corn_ms2["corning_row_id"] == crow_id]
        has_b3 = int((c_specs_sub["quality_tier"] == "B3_UnverifiedPurity_2023CSV").sum()) > 0

        if disp == "SHARED_MERGE_WITH_EPPENDORF_V013":
            fid = clean_str(cr["v013_feature_id"])
            assert fid in feat_records, f"Corning shared target {crow_id} points to unknown feature {fid}"
            f = feat_records[fid]
            f["containers_list"] = sort_containers(f["containers_list"].split(";") + ["Corning"])
            f["paper_id"] = merge_semi(f["paper_id"], cid_paper)
            f["in_original_paper"] = True
            f["paper_containers"] = sort_containers(f["paper_containers"].split(";") + ["Corning"])
            # Ensure Bruker platform is noted
            f["platforms_list"] = merge_semi(f["platforms_list"], "Bruker_maXisII")
            if pd.isna(f["rt_bruker_min"]):
                f["rt_bruker_min"] = round(rt, 3)

            fce_map[(fid, "Corning")] = {
                "feature_id": fid,
                "container": "Corning",
                "in_container_paper": True,
                "container_paper_id": cid_paper,
                "n_platforms_in_container": 1,
                "platforms_in_container": "Bruker_maXisII",
                "blank_fc": np.nan,
                "n_replicates": 3,
                "blank_coverage": "Corning_2023_UBQ_3of3_paper",
                "has_ms2": has_b3,
                "best_ms2_grade_in_container": "C" if has_b3 else "D",
            }
            n_corn_merged += 1
        else:
            # New Corning-unique feature
            fid = alloc_feat_id(pol)
            sgroup = clean_str(cr["series_group"])
            action = clean_str(cr["recommended_action"])
            sname = clean_str(cr["structural_name"])
            sform = clean_str(cr["formula"])
            ssmi = clean_str(cr["smiles"])
            sik = clean_str(cr["inchikey"])
            sclass = clean_str(cr["chemical_class"])
            alevel = clean_str(cr["annotation_level"])
            is_endo = bool(cr["is_endogenous_lipid_mimic"])
            vadduct = clean_str(cr["verified_adduct"]) or ("[M+H]+" if pol == "Pos" else "[M-H]-")

            # Choose or allocate compound_id
            if sgroup in corning_series_to_cmp:
                cmp_id = corning_series_to_cmp[sgroup]
            elif sgroup.startswith(("PTFE_C2H4_", "AdductPair_")):
                # Only group Corning-unique members into a shared compound if their adducts are distinct
                if sgroup not in corning_new_series_cmp:
                    cmp_id = alloc_cmp_id()
                    corning_new_series_cmp[sgroup] = cmp_id
                    comp_records[cmp_id] = {
                        "compound_id": cmp_id,
                        "paper_ids": cid_paper,
                        "polarities": pol,
                        "n_ion_features": 0,
                        "rep_mz": round(mz, 5),
                        "canonical_rt_dionex_min": round(rt, 3),
                        "structural_name": sname,
                        "formula": sform,
                        "smiles": ssmi,
                        "inchikey": sik,
                        "chemical_class": sclass,
                        "annotation_level": alevel,
                        "keller2008_putative_note": "",
                        "is_endogenous_lipid_mimic": is_endo,
                        "solvent_overlap_flag": bool(cr["solvent_overlap_flag"]),
                        "recommended_action": action,
                        "homologue_series_id": "",
                        "homologue_step_name": "",
                        "library_role": "CANDIDATE_MS1_POOL",
                        "in_original_paper": True,
                        "paper_containers": "Corning",
                        "containers_list": "Corning",
                        "n_containers": 1,
                        "is_cross_container": False,
                        "quality_grade": "D",
                        "endogenous_analogue_status": ACTION_TO_ENDO_STATUS[action],
                    }
                else:
                    cmp_id = corning_new_series_cmp[sgroup]
            else:
                cmp_id = alloc_cmp_id()
                comp_records[cmp_id] = {
                    "compound_id": cmp_id,
                    "paper_ids": cid_paper,
                    "polarities": pol,
                    "n_ion_features": 0,
                    "rep_mz": round(mz, 5),
                    "canonical_rt_dionex_min": round(rt, 3),
                    "structural_name": sname,
                    "formula": sform,
                    "smiles": ssmi,
                    "inchikey": sik,
                    "chemical_class": sclass,
                    "annotation_level": alevel,
                    "keller2008_putative_note": "",
                    "is_endogenous_lipid_mimic": is_endo,
                    "solvent_overlap_flag": bool(cr["solvent_overlap_flag"]),
                    "recommended_action": action,
                    "homologue_series_id": "",
                    "homologue_step_name": "",
                    "library_role": "CANDIDATE_MS1_POOL",
                    "in_original_paper": True,
                    "paper_containers": "Corning",
                    "containers_list": "Corning",
                    "n_containers": 1,
                    "is_cross_container": False,
                    "quality_grade": "D",
                    "endogenous_analogue_status": ACTION_TO_ENDO_STATUS[action],
                }

            feat_records[fid] = {
                "feature_id": fid,
                "legacy_v013_feature_id": "",
                "compound_id": cmp_id,
                "polarity": pol,
                "source_origin": "Corning_2023_UBQ_55",
                "paper_id": cid_paper,
                "in_original_paper": True,
                "paper_containers": "Corning",
                "known_adduct_parent_paper_id": "",
                "canonical_mz": round(mz, 5),
                "paper_mz": round(mz, 5),
                "charge": 1,
                "adduct": vadduct,
                "canonical_rt_dionex_min": round(rt, 3),
                "rt_bruker_min": round(rt, 3),
                "rt_qehf_min": np.nan,
                "rt_agilent_min": np.nan,
                "rt_agilent_source": "",
                "rt_exploris_min": np.nan,
                "rt_exploris_source": "",
                "n_platforms_detected": 1,
                "platforms_list": "Bruker_maXisII",
                "blank_evidence_tier": "Corning_2023_UBQ_3of3_paper",
                "solvent_overlap_flag": bool(cr["solvent_overlap_flag"]),
                "solvent_overlap_source": clean_str(cr["solvent_overlap_source"]),
                "is_endogenous_lipid_mimic": is_endo,
                "recommended_action": action,
                "endogenous_analogue_status": ACTION_TO_ENDO_STATUS[action],
                "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
                "n_spectra_total": 0,
                "n_spectra_AHigh": 0,
                "best_ms2_tier": "None",
                "ms2_conflict_flag": False,
                "library_role": "CANDIDATE_MS1_POOL",
                "quality_grade": "D",
                "n_spectra_core_AHigh": 0,
                "n_spectra_extended": 0,
                "candidate_substatus": "MS1_Only",
                "containers_list": "Corning",
                "n_containers": 1,
                "is_cross_container": False,
            }
            fce_map[(fid, "Corning")] = {
                "feature_id": fid,
                "container": "Corning",
                "in_container_paper": True,
                "container_paper_id": cid_paper,
                "n_platforms_in_container": 1,
                "platforms_in_container": "Bruker_maXisII",
                "blank_fc": np.nan,
                "n_replicates": 3,
                "blank_coverage": "Corning_2023_UBQ_3of3_paper",
                "has_ms2": has_b3,
                "best_ms2_grade_in_container": "C" if has_b3 else "D",
            }
            n_corn_added += 1

        # Attach cleaned Corning 2023 CSV spectra (strictly B3_UnverifiedPurity_2023CSV or C_LowSignal, NEVER A_High!)
        for _, cs in c_specs_sub.iterrows():
            tier_c = clean_str(cs["quality_tier"])
            assert tier_c != "A_High", f"Corning 2023 CSV spectrum {crow_id} cannot be A_High!"
            f_tgt = feat_records[fid]
            canon_mz = float(f_tgt["canonical_mz"])
            obs_mz = float(cs["precursor_mz"])
            pks = sanitize_v020(cs["consensus_ms2"], min(canon_mz, obs_mz), instrument="Bruker_maXisII")
            if not pks:
                continue
            qc = spectrum_qc_metrics(pks, obs_mz)
            spec_records.append({
                "spectrum_id": alloc_spec_id(),
                "feature_id": fid,
                "polarity": pol,
                "instrument": "Bruker_maXisII",
                "analyzer_type": "QTOF",
                "acq_mode": "Targeted_CID_2023CSV",
                "collision_energy": clean_str(cs["collision_energy"]),
                "precursor_mz": round(canon_mz, 5),
                "obs_prec_mz": round(obs_mz, 5),
                "prec_offset_ppm": round((obs_mz - canon_mz) / canon_mz * 1e6, 2),
                "obs_rt_min": round(float(cs["apex_rt_min"]), 3),
                "dionex_rt_min": round(float(cs["apex_rt_min"]), 3),
                "quality_tier": tier_c,
                "spec_quality": TIER_TO_SPEC_QUALITY[tier_c],
                "precursor_purity": np.nan,
                "ms2_snr": round(float(cs["ms2_snr"]), 2),
                "max_ms2_bp": round(float(cs["max_ms2_bp"]), 1),
                "low_mass_cutoff_da": 50.0,
                "precursor_int_frac": qc["prec_frac"],
                "precursor_iso_frac": qc["prec_iso_frac"],
                "n_peaks": qc["n_peaks"],
                "n_non_prec_gt5pct": qc["n_np5"],
                "source_spectrum_id": f"CORN2023_{crow_id}_{clean_str(cs['collision_energy'])}",
                "peaks_json": json.dumps(pks),
                "cross_plat_ms2_max_cos": np.nan,
                "ms2_conflict_flag": False,
                "is_primary_representative": False,
                "recommended_action": f_tgt["recommended_action"],
                "containers_list": "Corning",
                "rt_extrapolated_gt25m": False,
            })
            n_corn_specs += 1

    # Attach the 2 clean rescued extra Corning B3 spectra (DBP [M+H]+ CID40 -> LCAT_E_POS_0250; [Na8(HCOO)9]- -> new Neg feature)
    resc_extra = corn_extra[corn_extra["classification"] == "RESCUED_NON_UBQ_SPECTRUM"]
    for _, rx in resc_extra.iterrows():
        pol = clean_str(rx["polarity"])
        obs_mz = float(rx["obs_prec_mz"])
        obs_rt = float(rx["apex_rt_min"])
        ce = clean_str(rx["collision_energy"])
        if pol == "Pos" and abs(obs_mz - 279.1591) < 0.01:
            fid = "LCAT_E_POS_0250"
            f_tgt = feat_records[fid]
            f_tgt["containers_list"] = sort_containers(f_tgt["containers_list"].split(";") + ["Corning"])
            fce_map[(fid, "Corning")] = {
                "feature_id": fid,
                "container": "Corning",
                "in_container_paper": False,
                "container_paper_id": "",
                "n_platforms_in_container": 1,
                "platforms_in_container": "Bruker_maXisII",
                "blank_fc": np.nan,
                "n_replicates": int(rx["n_raw_scans"]),
                "blank_coverage": "Corning_2023_Raw_Rescued",
                "has_ms2": True,
                "best_ms2_grade_in_container": "C",
            }
        elif pol == "Neg" and abs(obs_mz - 588.8976) < 0.02:
            fid = alloc_feat_id("Neg")
            cmp_id = alloc_cmp_id()
            comp_records[cmp_id] = {
                "compound_id": cmp_id,
                "paper_ids": "",
                "polarities": "Neg",
                "n_ion_features": 1,
                "rep_mz": round(obs_mz, 5),
                "canonical_rt_dionex_min": round(obs_rt, 3),
                "structural_name": "Sodium formate cluster [Na8(HCOO)9]-",
                "formula": "C9H9Na8O18-",
                "smiles": "",
                "inchikey": "",
                "chemical_class": "Inorganic borosilicate sodium formate cluster",
                "annotation_level": "L2_Inorganic_Cluster_Series_Confirmed",
                "keller2008_putative_note": "",
                "is_endogenous_lipid_mimic": False,
                "solvent_overlap_flag": False,
                "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
                "homologue_series_id": "",
                "homologue_step_name": "",
                "library_role": "PRIMARY_MS2_EXTENDED",
                "in_original_paper": False,
                "paper_containers": "",
                "containers_list": "Corning",
                "n_containers": 1,
                "is_cross_container": False,
                "quality_grade": "C",
                "endogenous_analogue_status": "CONFIRMED_EXOGENOUS",
            }
            feat_records[fid] = {
                "feature_id": fid,
                "legacy_v013_feature_id": "",
                "compound_id": cmp_id,
                "polarity": "Neg",
                "source_origin": "Corning_2023_Raw_Rescued",
                "paper_id": "",
                "in_original_paper": False,
                "paper_containers": "",
                "known_adduct_parent_paper_id": "",
                "canonical_mz": round(obs_mz, 5),
                "paper_mz": np.nan,
                "charge": 1,
                "adduct": "[M]-",
                "canonical_rt_dionex_min": round(obs_rt, 3),
                "rt_bruker_min": round(obs_rt, 3),
                "rt_qehf_min": np.nan,
                "rt_agilent_min": np.nan,
                "rt_agilent_source": "",
                "rt_exploris_min": np.nan,
                "rt_exploris_source": "",
                "n_platforms_detected": 1,
                "platforms_list": "Bruker_maXisII",
                "blank_evidence_tier": "Corning_2023_Raw_Rescued",
                "solvent_overlap_flag": False,
                "solvent_overlap_source": "",
                "is_endogenous_lipid_mimic": False,
                "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
                "endogenous_analogue_status": "CONFIRMED_EXOGENOUS",
                "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
                "n_spectra_total": 1,
                "n_spectra_AHigh": 0,
                "best_ms2_tier": "B3_UnverifiedPurity_2023CSV",
                "ms2_conflict_flag": False,
                "library_role": "PRIMARY_MS2_EXTENDED",
                "quality_grade": "C",
                "n_spectra_core_AHigh": 0,
                "n_spectra_extended": 1,
                "candidate_substatus": "Primary_Extended_B1_B2_B3_or_Conflict",
                "containers_list": "Corning",
                "n_containers": 1,
                "is_cross_container": False,
            }
            fce_map[(fid, "Corning")] = {
                "feature_id": fid,
                "container": "Corning",
                "in_container_paper": False,
                "container_paper_id": "",
                "n_platforms_in_container": 1,
                "platforms_in_container": "Bruker_maXisII",
                "blank_fc": np.nan,
                "n_replicates": int(rx["n_raw_scans"]),
                "blank_coverage": "Corning_2023_Raw_Rescued",
                "has_ms2": True,
                "best_ms2_grade_in_container": "C",
            }
            n_corn_added += 1
        else:
            continue

        f_tgt = feat_records[fid]
        canon_mz = float(f_tgt["canonical_mz"])
        pks = sanitize_v020(rx["consensus_ms2"], min(canon_mz, obs_mz), instrument="Bruker_maXisII")
        if pks:
            qc = spectrum_qc_metrics(pks, obs_mz)
            spec_records.append({
                "spectrum_id": alloc_spec_id(),
                "feature_id": fid,
                "polarity": pol,
                "instrument": "Bruker_maXisII",
                "analyzer_type": "QTOF",
                "acq_mode": "Targeted_CID_2023CSV",
                "collision_energy": ce,
                "precursor_mz": round(canon_mz, 5),
                "obs_prec_mz": round(obs_mz, 5),
                "prec_offset_ppm": round((obs_mz - canon_mz) / canon_mz * 1e6, 2),
                "obs_rt_min": round(obs_rt, 3),
                "dionex_rt_min": round(obs_rt, 3),
                "quality_tier": "B3_UnverifiedPurity_2023CSV",
                "spec_quality": "UnverifiedPurity_2023CSV",
                "precursor_purity": np.nan,
                "ms2_snr": 10.0,
                "max_ms2_bp": 500.0,
                "low_mass_cutoff_da": 50.0,
                "precursor_int_frac": qc["prec_frac"],
                "precursor_iso_frac": qc["prec_iso_frac"],
                "n_peaks": qc["n_peaks"],
                "n_non_prec_gt5pct": qc["n_np5"],
                "source_spectrum_id": f"CORN2023_EXTRA_{pol}_{obs_mz:.4f}_{ce}",
                "peaks_json": json.dumps(pks),
                "cross_plat_ms2_max_cos": np.nan,
                "ms2_conflict_flag": False,
                "is_primary_representative": False,
                "recommended_action": f_tgt["recommended_action"],
                "containers_list": "Corning",
                "rt_extrapolated_gt25m": False,
            })
            n_corn_specs += 1

    print(f"Stage 2 complete: Corning merged={n_corn_merged}, added={n_corn_added}, quarantined={n_corn_quar}, spectra={n_corn_specs}", flush=True)

    # ------------------------------------------------------------------
    # STAGE 3: Integrate Refreshed Phase 1A (Exploris) & Phase 1B (QE HF)
    #          for Fisher & Axygen (Pos-only, Rules A1-A4 + Lipid Pre-Screen)
    # ------------------------------------------------------------------
    print("\n--- Stage 3: Integrating Fisher & Axygen (Rules A1-A4 + Lipid Pre-Screen) ---", flush=True)

    # Helper to screen Pos SPLASH M0 primary adducts & SI1 solvents
    splash_pos_m0 = splash_df[
        (splash_df["polarity"] == "Pos")
        & (splash_df["isotopologue_type"].fillna("M0") == "M0")
        & (splash_df["adduct"].isin(PRIMARY_M0_SPLASH_ADDUCTS))
    ].copy()
    sp_m0_idx = fast_mz_rt_index(splash_pos_m0["theoretical_mz"].values.astype(float), splash_pos_m0["avg_rt_dionex_min"].values.astype(float))

    solv_pos = solv_df[solv_df["polarity"] == "Pos"].copy()
    solv_pos_idx = fast_mz_rt_index(solv_pos["mz"].values.astype(float), solv_pos["rt_min"].values.astype(float))

    def is_splash_m0_pos(mz, rt):
        return len(query_mz_rt(mz, rt, sp_m0_idx, ppm=15.0, drt=1.0)) > 0

    def check_solvent_pos(mz, rt):
        hits = query_mz_rt(mz, rt, solv_pos_idx, ppm=10.0, drt=0.40)
        if len(hits) == 0:
            return False, ""
        sub = solv_pos.iloc[hits]
        src = ";".join(sorted(set(sub["source_table"].astype(str) + "_" + sub["solvent"].astype(str))))
        return True, src

    # Index ONLY usable (EXTENDED_TIERS, non-C_LowSignal) Pos feature spectra for MS2 merge guard!
    # Store (peaks, is_core_ahigh, ce) so Core-vs-Core merge guard cannot be fooled by B1/B2/B3 or CE20!
    CE20_SET = {"CID20", "sHCD15-20-25"}
    CE40_SET = {"CID40", "sHCD35-40-45", "sHCD30-40-50", "sHCD30-35-40-45-50"}
    feat_spec_peaks = {}  # fid -> list of (peaks, is_core, ce)
    for sr in spec_records:
        if sr["quality_tier"] in EXTENDED_TIERS:
            fid = sr["feature_id"]
            is_c = (sr["quality_tier"] == "A_High") and (not bool(sr["ms2_conflict_flag"]))
            feat_spec_peaks.setdefault(fid, []).append((json.loads(sr["peaks_json"]), is_c, clean_str(sr["collision_energy"])))

    lipid_prescreen_log = []
    excluded_carryover_log = []
    splash_blocked_mc = 0
    ms2_merge_blocked_mc = 0
    container_ms1_pools = {}  # cont -> DataFrame of clean 2-plat MS1 candidates (for cross-container A3 rule)

    def build_container_ms2_candidates(cont):
        """Construct clean Fisher or Axygen MS2 candidates under Rules A1, A2, A4."""
        cont_cap = cont.capitalize()
        ex_ms1 = pd.read_parquet(EX_DIR / "step2_ms1" / f"exploris2026_{cont}_pos_aligned_ms1.parquet")
        ex_ms2 = pd.read_parquet(EX_DIR / "step3_ms2" / f"exploris2026_{cont}_pos_ms2_library.parquet")
        qe_all_ms1 = pd.read_parquet(QE_DIR / f"qehf_{cont}_pos_aligned_ms1.parquet")
        qe_enr_ms1 = pd.read_csv(QE_DIR / f"qehf_{cont}_pos_enriched_monoisotopic_ms1.csv")

        # Map Exploris RTs cleanly using synced dionex_rt_pred_min if present else refitted curve
        if "dionex_rt_pred_min" in ex_ms1.columns:
            ex_ms1["pred_dionex_rt"] = np.maximum(0.0, ex_ms1["dionex_rt_pred_min"].astype(float))
        else:
            ex_ms1["pred_dionex_rt"] = np.maximum(0.0, f_ex26_to_dionex(ex_ms1["rt_min"].values))
        if "dionex_rt_pred_min" in ex_ms2.columns:
            ex_ms2["pred_dionex_rt"] = np.maximum(0.0, ex_ms2["dionex_rt_pred_min"].astype(float))
        else:
            ex_ms2["pred_dionex_rt"] = np.maximum(0.0, f_ex26_to_dionex(ex_ms2["apex_rt_min"].values))

        # Index QE HF blank-dominated MS1 (FC < 2.0 in blank range) to enforce Rule A4 (block Atmer 163 FC=0.97 bleeds!)
        qe_blk_dom = qe_all_ms1[
            (qe_all_ms1["blank_coverage"].astype(str) == "in_blank_range_250_1000")
            & (qe_all_ms1["fc_vs_allclean_blk"].fillna(0.0) < 2.0)
        ].copy()
        qe_blk_dom_idx = fast_mz_rt_index(qe_blk_dom["mz"].values.astype(float), qe_blk_dom["rt_min"].values.astype(float))

        # Index QE HF enriched monoisotopic MS1 (FC >= 3.0 in blank range) for Rule A1 & Grade B verification!
        qe_enr_fc3 = qe_enr_ms1[
            (qe_enr_ms1["blank_coverage"].astype(str) == "in_blank_range_250_1000")
            & (qe_enr_ms1["fc_vs_allclean_blk"].fillna(0.0) >= 3.0)
        ].copy()
        qe_enr_fc3_idx = fast_mz_rt_index(qe_enr_fc3["mz"].values.astype(float), qe_enr_fc3["rt_min"].values.astype(float))
        qe_enr_all_idx = fast_mz_rt_index(qe_enr_ms1["mz"].values.astype(float), qe_enr_ms1["rt_min"].values.astype(float))

        # Index Exploris enriched monoisotopic MS1 (FC_chevid >= 3.0, n_sets >= 2, non-blank-dominated)
        ex_enr_ms1 = ex_ms1[
            (~ex_ms1["is_c13_isotope"].astype(bool))
            & (~ex_ms1["blank_dominated_flag"].astype(bool))
            & (ex_ms1["fc_vs_blank_chevid"].fillna(0.0) >= 3.0)
            & (ex_ms1["n_sets"] >= 2)
        ].copy()
        ex_enr_ms1_idx = fast_mz_rt_index(ex_enr_ms1["mz"].values.astype(float), ex_enr_ms1["pred_dionex_rt"].values.astype(float))

        # Save 2-platform MS1 pool for Stage 3B (Grade D Rule A3)
        ms1_rows = []
        sa_col = f"SA_{cont_cap}_n"
        st_col = f"St_{cont_cap}_n"
        for _, qr in qe_enr_ms1.iterrows():
            qmz, qrt = float(qr["mz"]), float(qr["rt_min"])
            qcov = clean_str(qr["blank_coverage"])
            qfc = float(qr["fc_vs_allclean_blk"]) if pd.notna(qr["fc_vs_allclean_blk"]) else np.nan
            if qcov == "in_blank_range_250_1000" and (pd.isna(qfc) or qfc < 3.0):
                continue
            hits = query_mz_rt(qmz, qrt, ex_enr_ms1_idx, ppm=10.0, drt=0.40)
            if len(hits) == 0:
                continue
            sub_e = ex_enr_ms1.iloc[hits]
            best_e = sub_e.iloc[sub_e["fc_vs_blank_chevid"].values.argmax()]
            ex_fc = float(best_e["fc_vs_blank_chevid"])
            ex_nsets = int(best_e["n_sets"])
            qe_rep = int(qr.get(st_col, 0)) + int(qr.get(sa_col, 0))
            strict_10x = (
                ex_fc >= 10.0
                and ex_nsets >= 3
                and ((qcov == "in_blank_range_250_1000" and qfc >= 10.0) or (qcov != "in_blank_range_250_1000" and int(qr.get(st_col, 0)) >= 2))
            )
            ms1_rows.append({
                "mz": qmz,
                "rt": qrt,
                "ex_rt_obs": float(best_e["rt_min"]),
                "ex_fc": ex_fc,
                "ex_nsets": ex_nsets,
                "qe_fc": qfc,
                "qe_rep": qe_rep,
                "qe_cov": qcov,
                "strict_10x": strict_10x,
            })
        container_ms1_pools[cont_cap] = pd.DataFrame(ms1_rows)

        # Clean Exploris A_High MS2 (sanitize + strict v0.2.0 gates)
        ex_clean = []
        for _, r in ex_ms2.iterrows():
            if clean_str(r["quality_tier"]) != "A_High":
                continue
            if bool(r["is_c13_isotope_ms1"]) or bool(r["blank_dominated_flag"]) or bool(r["blank_dominated_ms1_flag"]):
                continue
            if bool(r["detected_in_blank_ms1"]) and (pd.isna(r["fc_vs_blank_chevid"]) or float(r["fc_vs_blank_chevid"]) < 3.0):
                continue
            pmz = float(r["precursor_mz"])
            if 226.50 <= pmz <= 226.92:
                continue
            pur = float(r["precursor_purity"]) if pd.notna(r["precursor_purity"]) else np.nan
            snr = float(r["ms2_snr"]) if pd.notna(r["ms2_snr"]) else 0.0
            if pd.isna(pur) or pur < 0.70 or snr < 5.0:
                continue
            pks = sanitize_v020(r["consensus_ms2"], pmz, instrument="Thermo_Exploris240")
            qc = spectrum_qc_metrics(pks, pmz)
            if qc["n_peaks"] < 2 or qc["n_np5"] < 2 or qc["fmd"] >= 3 or qc["is_59_dom"]:
                continue
            obs_rt = float(r["apex_rt_min"])
            pred_rt = float(r["pred_dionex_rt"])
            extrap = bool(r["rt_extrapolated_gt25m"]) if "rt_extrapolated_gt25m" in r.index and pd.notna(r["rt_extrapolated_gt25m"]) else (obs_rt > 24.5 or pred_rt > 25.0)
            ex_clean.append({
                "ms2_id": clean_str(r["ms2_id"]),
                "pmz": pmz,
                "obs_rt": obs_rt,
                "dionex_rt": round(pred_rt, 3),
                "rt_extrap": extrap,
                "ms1_fid": clean_str(r["ms1_feature_id"]),
                "fc": float(r["fc_vs_blank_chevid"]) if pd.notna(r["fc_vs_blank_chevid"]) else np.nan,
                "n_rounds": int(r["n_rounds"]),
                "pur": round(pur, 3),
                "snr": round(snr, 2),
                "bp": round(float(r["max_ms2_bp"]), 1),
                "ce": "sHCD30-35-40-45-50",
                "peaks": pks,
                "qc": qc,
                "used": False,
            })
        ex_mzs = np.array([x["pmz"] for x in ex_clean], dtype=np.float64)
        ex_rts = np.array([x["dionex_rt"] for x in ex_clean], dtype=np.float64)
        ex_idx = fast_mz_rt_index(ex_mzs, ex_rts)

        # Clean QE HF A_High MS2 (both sHCD40 and sHCD20 for Fisher; sHCD20 for Axygen)
        qe_files = [("sHCD35-40-45", f"qehf_{cont}_pos_shcd40_ms2.parquet"), ("sHCD15-20-25", f"qehf_{cont}_pos_shcd20_ms2.parquet")] if cont == "fisher" else [("sHCD15-20-25", f"qehf_{cont}_pos_shcd20_ms2.parquet")]
        qe_clean = []
        for ce_norm, fn in qe_files:
            qm = pd.read_parquet(QE_DIR / fn)
            for _, r in qm.iterrows():
                if clean_str(r["quality_tier"]) != "A_High":
                    continue
                if bool(r["is_c13_isotope"]):
                    continue
                if "ms1_blank_dominated_flag" in r.index and bool(r["ms1_blank_dominated_flag"]):
                    continue
                pmz = float(r["precursor_mz"])
                rt_q = float(r["rt_min"])
                cov = clean_str(r["blank_coverage"])
                qfc = float(r["ms1_fc_vs_allclean_blk"]) if pd.notna(r["ms1_fc_vs_allclean_blk"]) else np.nan
                ms1_fid = clean_str(r["ms1_feature_id"])
                # Block blank-dominated in-range features
                if cov == "in_blank_range_250_1000" and (pd.isna(qfc) or qfc < 3.0):
                    continue
                # Rule A4: if unlinked, check proximity to ANY blank-dominated (FC<2) QE HF MS1 feature (blocks Atmer 163!)
                is_unlinked = (ms1_fid == "")
                if is_unlinked and len(query_mz_rt(pmz, rt_q, qe_blk_dom_idx, ppm=10.0, drt=0.40)) > 0:
                    continue
                pur = float(r["precursor_purity"]) if pd.notna(r["precursor_purity"]) else np.nan
                snr = float(r["ms2_snr"]) if pd.notna(r["ms2_snr"]) else 0.0
                bp = float(r["max_ms2_bp"]) if pd.notna(r["max_ms2_bp"]) else 0.0
                if pd.isna(pur) or pur < 0.70 or snr < 5.0 or bp < 15000.0:
                    continue
                pks = sanitize_v020(r["consensus_ms2"], pmz, instrument="Thermo_QExactive_HF")
                qc = spectrum_qc_metrics(pks, pmz)
                if qc["n_peaks"] < 2 or qc["n_np5"] < 2 or qc["fmd"] >= 3 or qc["is_59_dom"]:
                    continue
                qe_clean.append({
                    "ms2_id": clean_str(r["ms2_id"]),
                    "pmz": pmz,
                    "rt": round(rt_q, 3),
                    "ms1_fid": ms1_fid,
                    "is_unlinked": is_unlinked,
                    "cov": cov or ("unlinked_ms1" if is_unlinked else ""),
                    "fc": qfc,
                    "pur": round(pur, 3),
                    "snr": round(snr, 2),
                    "bp": round(bp, 1),
                    "ce": ce_norm,
                    "peaks": pks,
                    "qc": qc,
                })

        # Group QE HF spectra by (ms1_fid if linked else tight 10ppm/0.25m cluster) so sHCD40+sHCD20 belong to one candidate!
        qe_groups = []  # list of dict with representative mz/rt and list of qe specs
        linked_map = {}
        for q in qe_clean:
            if not q["is_unlinked"]:
                if q["ms1_fid"] not in linked_map:
                    linked_map[q["ms1_fid"]] = len(qe_groups)
                    qe_groups.append({"pmz": q["pmz"], "rt": q["rt"], "ms1_fid": q["ms1_fid"], "is_unlinked": False, "fc": q["fc"], "cov": q["cov"], "qspecs": [q]})
                else:
                    g = qe_groups[linked_map[q["ms1_fid"]]]
                    g["qspecs"].append(q)
            else:
                placed = False
                for g in qe_groups:
                    if g["is_unlinked"] and abs(g["pmz"] - q["pmz"]) / g["pmz"] * 1e6 <= 10.0 and abs(g["rt"] - q["rt"]) <= 0.25:
                        g["qspecs"].append(q)
                        placed = True
                        break
                if not placed:
                    qe_groups.append({"pmz": q["pmz"], "rt": q["rt"], "ms1_fid": "", "is_unlinked": True, "fc": np.nan, "cov": "unlinked_ms1", "qspecs": [q]})

        # Deterministically select canonical RT/m/z anchor per QE HF group:
        # prefer sHCD35-40-45 over sHCD15-20-25, then highest max_ms2_bp (tie-broken by purity, snr, ms2_id)
        # instead of blindly overwriting with the last spectrum in iteration order.
        for g in qe_groups:
            anchor = max(
                g["qspecs"],
                key=lambda q: (
                    1 if q["ce"] == "sHCD35-40-45" else 0,
                    float(q["bp"]),
                    float(q["pur"]),
                    float(q["snr"]),
                    q["ms2_id"],
                ),
            )
            g["pmz"], g["rt"] = anchor["pmz"], anchor["rt"]

        candidates = []

        # (1) Process QE HF groups -> match Exploris A_High (Grade A via Rule A2/A4) OR Exploris MS1 (Grade B)
        for g in qe_groups:
            qmz, qrt = g["pmz"], g["rt"]
            ehits = query_mz_rt(qmz, qrt, ex_idx, ppm=10.0, drt=0.40)
            best_ex_i, best_c50, best_c85 = None, -1.0, np.nan
            for ei in ehits:
                ex = ex_clean[ei]
                for qs in g["qspecs"]:
                    c50, _, _, _ = cosine_noprec(qs["peaks"], ex["peaks"], qmz, min_mz=50.0)
                    c85, _, _, _ = cosine_noprec(qs["peaks"], ex["peaks"], qmz, min_mz=85.0)
                    if pd.notna(c50) and c50 > best_c50:
                        best_c50 = float(c50)
                        best_c85 = float(c85) if pd.notna(c85) else np.nan
                        best_ex_i = ei

            if best_ex_i is not None and best_c50 >= 0.50:
                # Rule A2 & A4: confirmed 2-platform Grade A!
                ex = ex_clean[best_ex_i]
                # For unlinked QE HF (Rule A4), also require Exploris is MS1-linked or FC>=3 and non-blank
                if g["is_unlinked"] and (ex["ms1_fid"] == "" or (pd.notna(ex["fc"]) and ex["fc"] < 3.0)):
                    continue
                ex["used"] = True
                specs_out = []
                for qs in g["qspecs"]:
                    specs_out.append({
                        "inst": "Thermo_QExactive_HF", "analyzer": "Orbitrap", "acq": "Untargeted_Top8_DDA_sHCD",
                        "ce": qs["ce"], "obs_mz": qs["pmz"], "obs_rt": qs["rt"], "dionex_rt": qs["rt"],
                        "tier": "A_High", "pur": qs["pur"], "snr": qs["snr"], "bp": qs["bp"],
                        "src_id": qs["ms2_id"], "peaks": qs["peaks"], "qc": qs["qc"],
                        "xcos": round(best_c50, 4), "conflict": False, "rt_extrap": False,
                    })
                specs_out.append({
                    "inst": "Thermo_Exploris240", "analyzer": "Orbitrap", "acq": "AcquireX_ddMS2_sHCD",
                    "ce": ex["ce"], "obs_mz": ex["pmz"], "obs_rt": ex["obs_rt"], "dionex_rt": ex["dionex_rt"],
                    "tier": "A_High", "pur": ex["pur"], "snr": ex["snr"], "bp": ex["bp"],
                    "src_id": ex["ms2_id"], "peaks": ex["peaks"], "qc": ex["qc"],
                    "xcos": round(best_c50, 4), "conflict": False, "rt_extrap": ex["rt_extrap"],
                })
                candidates.append({
                    "container": cont_cap, "mz": qmz, "dionex_rt": qrt, "rt_qehf": qrt, "rt_exploris": round(ex["obs_rt"], 3),
                    "target_grade": "A", "platforms": ["Thermo_QExactive_HF", "Thermo_Exploris240"],
                    "qe_fc": g["fc"], "ex_fc": ex["fc"], "in_qehf_enr": not g["is_unlinked"],
                    "n_reps": max(2, ex["n_rounds"]), "blank_cov": g["cov"],
                    "specs": specs_out,
                })
            elif not g["is_unlinked"]:
                # Linked QE HF A_High (FC >= 3 in blank range): admit as Grade B if Exploris MS1 confirms (FC>=3, n_sets>=2, <=10ppm, <=0.40m) AND no <0.30 Exploris MS2 conflict!
                if best_ex_i is not None and best_c50 < 0.30:
                    # Cross-platform conflict -> demote to Grade C (Extended) with conflict flag!
                    ex = ex_clean[best_ex_i]
                    ex["used"] = True
                    specs_out = []
                    for qs in g["qspecs"]:
                        specs_out.append({
                            "inst": "Thermo_QExactive_HF", "analyzer": "Orbitrap", "acq": "Untargeted_Top8_DDA_sHCD",
                            "ce": qs["ce"], "obs_mz": qs["pmz"], "obs_rt": qs["rt"], "dionex_rt": qs["rt"],
                            "tier": "A_High", "pur": qs["pur"], "snr": qs["snr"], "bp": qs["bp"],
                            "src_id": qs["ms2_id"], "peaks": qs["peaks"], "qc": qs["qc"],
                            "xcos": round(best_c50, 4), "conflict": True, "rt_extrap": False,
                        })
                    specs_out.append({
                        "inst": "Thermo_Exploris240", "analyzer": "Orbitrap", "acq": "AcquireX_ddMS2_sHCD",
                        "ce": ex["ce"], "obs_mz": ex["pmz"], "obs_rt": ex["obs_rt"], "dionex_rt": ex["dionex_rt"],
                        "tier": "A_High", "pur": ex["pur"], "snr": ex["snr"], "bp": ex["bp"],
                        "src_id": ex["ms2_id"], "peaks": ex["peaks"], "qc": ex["qc"],
                        "xcos": round(best_c50, 4), "conflict": True, "rt_extrap": ex["rt_extrap"],
                    })
                    candidates.append({
                        "container": cont_cap, "mz": qmz, "dionex_rt": qrt, "rt_qehf": qrt, "rt_exploris": round(ex["obs_rt"], 3),
                        "target_grade": "C", "platforms": ["Thermo_QExactive_HF", "Thermo_Exploris240"],
                        "qe_fc": g["fc"], "ex_fc": ex["fc"], "in_qehf_enr": True,
                        "n_reps": max(2, ex["n_rounds"]), "blank_cov": g["cov"],
                        "specs": specs_out,
                    })
                else:
                    em1_hits = query_mz_rt(qmz, qrt, ex_enr_ms1_idx, ppm=10.0, drt=0.40)
                    if len(em1_hits) > 0:
                        be = ex_enr_ms1.iloc[em1_hits[0]]
                        specs_out = []
                        for qs in g["qspecs"]:
                            specs_out.append({
                                "inst": "Thermo_QExactive_HF", "analyzer": "Orbitrap", "acq": "Untargeted_Top8_DDA_sHCD",
                                "ce": qs["ce"], "obs_mz": qs["pmz"], "obs_rt": qs["rt"], "dionex_rt": qs["rt"],
                                "tier": "A_High", "pur": qs["pur"], "snr": qs["snr"], "bp": qs["bp"],
                                "src_id": qs["ms2_id"], "peaks": qs["peaks"], "qc": qs["qc"],
                                "xcos": np.nan, "conflict": False, "rt_extrap": False,
                            })
                        candidates.append({
                            "container": cont_cap, "mz": qmz, "dionex_rt": qrt, "rt_qehf": qrt, "rt_exploris": round(float(be["rt_min"]), 3),
                            "target_grade": "B", "platforms": ["Thermo_QExactive_HF", "Thermo_Exploris240"],
                            "qe_fc": g["fc"], "ex_fc": float(be["fc_vs_blank_chevid"]), "in_qehf_enr": True,
                            "n_reps": int(be["n_sets"]), "blank_cov": g["cov"],
                            "specs": specs_out,
                        })

        # (2) Process remaining unused Exploris A_High -> Rule A1 rescues!
        #     - 150-1000 Da (esp. Axygen 550-1000 Da): Grade B ONLY if n_rounds>=2 AND ms1_linked AND FC_chevid>=3 AND QE HF MS1 FC>=3!
        #     - >1000 Da: Grade C (B5_SinglePlat_Gt1000Da) ONLY if n_rounds>=2 AND ms1_linked AND FC_chevid>=3!
        # Deduplicate remaining Exploris A_High by ms1_fid (keep highest bp)
        ex_rem_by_ms1 = {}
        for ex in ex_clean:
            if ex["used"] or ex["ms1_fid"] == "" or ex["n_rounds"] < 2:
                continue
            if pd.isna(ex["fc"]) or ex["fc"] < 3.0:
                continue
            if ex["ms1_fid"] not in ex_rem_by_ms1 or ex["bp"] > ex_rem_by_ms1[ex["ms1_fid"]]["bp"]:
                ex_rem_by_ms1[ex["ms1_fid"]] = ex

        for ex in ex_rem_by_ms1.values():
            emz, ert = ex["pmz"], ex["dionex_rt"]
            if emz <= 1000.0:
                # Rule A1 (550-1000 Da & <=1000 Da): MUST confirm QE HF MS1 FC >= 3.0!
                qhits = query_mz_rt(emz, ert, qe_enr_fc3_idx, ppm=10.0, drt=0.40)
                if len(qhits) == 0:
                    continue
                bq = qe_enr_fc3.iloc[qhits[0]]
                qfc_val = float(bq["fc_vs_allclean_blk"])
                qrt_val = float(bq["rt_min"])
                # Respect <=0.40 min drift from canonical RT
                candidates.append({
                    "container": cont_cap, "mz": emz, "dionex_rt": round(qrt_val, 3), "rt_qehf": round(qrt_val, 3), "rt_exploris": round(ex["obs_rt"], 3),
                    "target_grade": "B", "platforms": ["Thermo_QExactive_HF", "Thermo_Exploris240"],
                    "qe_fc": qfc_val, "ex_fc": ex["fc"], "in_qehf_enr": True,
                    "n_reps": ex["n_rounds"], "blank_cov": "in_blank_range_250_1000",
                    "specs": [{
                        "inst": "Thermo_Exploris240", "analyzer": "Orbitrap", "acq": "AcquireX_ddMS2_sHCD",
                        "ce": ex["ce"], "obs_mz": emz, "obs_rt": ex["obs_rt"], "dionex_rt": ex["dionex_rt"],
                        "tier": "A_High", "pur": ex["pur"], "snr": ex["snr"], "bp": ex["bp"],
                        "src_id": ex["ms2_id"], "peaks": ex["peaks"], "qc": ex["qc"],
                        "xcos": np.nan, "conflict": False, "rt_extrap": ex["rt_extrap"],
                    }],
                })
            else:
                # Rule A1 (>1000 Da): Grade C (Extended ONLY -> quality_tier = B5_SinglePlat_Gt1000Da, 0 in Core_AHigh!)
                # Check if also in Fisher QE HF >1000 Da MS1
                qhits = query_mz_rt(emz, ert, qe_enr_all_idx, ppm=10.0, drt=0.40)
                has_q_ms1 = len(qhits) > 0
                qrt_val = round(float(qe_enr_ms1.iloc[qhits[0]]["rt_min"]), 3) if has_q_ms1 else np.nan
                plats = ["Thermo_QExactive_HF", "Thermo_Exploris240"] if has_q_ms1 else ["Thermo_Exploris240"]
                candidates.append({
                    "container": cont_cap, "mz": emz, "dionex_rt": ex["dionex_rt"], "rt_qehf": qrt_val, "rt_exploris": round(ex["obs_rt"], 3),
                    "target_grade": "C", "platforms": plats,
                    "qe_fc": np.nan, "ex_fc": ex["fc"], "in_qehf_enr": has_q_ms1,
                    "n_reps": ex["n_rounds"], "blank_cov": "exploris_gt1000_singleplat_rescue",
                    "specs": [{
                        "inst": "Thermo_Exploris240", "analyzer": "Orbitrap", "acq": "AcquireX_ddMS2_sHCD",
                        "ce": ex["ce"], "obs_mz": emz, "obs_rt": ex["obs_rt"], "dionex_rt": ex["dionex_rt"],
                        "tier": "B5_SinglePlat_Gt1000Da", "pur": ex["pur"], "snr": ex["snr"], "bp": ex["bp"],
                        "src_id": ex["ms2_id"], "peaks": ex["peaks"], "qc": ex["qc"],
                        "xcos": np.nan, "conflict": False, "rt_extrap": ex["rt_extrap"],
                    }],
                })

        print(f"  [{cont_cap}] built {len(candidates)} MS2 candidates (A={sum(c['target_grade']=='A' for c in candidates)}, B={sum(c['target_grade']=='B' for c in candidates)}, C={sum(c['target_grade']=='C' for c in candidates)}) | 2-plat MS1 pool={len(container_ms1_pools[cont_cap])}", flush=True)
        return candidates

    mc_candidates = build_container_ms2_candidates("fisher") + build_container_ms2_candidates("axygen")

    # Sort candidates deterministically: Grade A first, then B, then C; Fisher before Axygen; ascending m/z & RT
    mc_candidates.sort(key=lambda c: (-GRADE_RANK[c["target_grade"]], 0 if c["container"] == "Fisher" else 1, c["mz"], c["dionex_rt"]))

    # Helper to rebuild fast Pos feature index dynamically (batching is fast since N~2500)
    def find_matching_pos_feature(q_mz, q_rt, q_specs, ppm=10.0, drt=0.40):
        """
        Rule A2 cross-container merge guard:
        Find best existing Pos feature within <=10 ppm & <=0.40 min.
        When BOTH existing and incoming have MS2, require max(cos85_noprec, cos50_noprec) >= 0.50!
        Returns (matched_fid or None, was_blocked_by_ms2_guard: bool).
        """
        best_fid, best_key, blocked = None, None, False
        for fid, f in feat_records.items():
            if f["polarity"] != "Pos":
                continue
            fmz = float(f["canonical_mz"])
            if abs(fmz - q_mz) / q_mz * 1e6 > ppm:
                continue
            frt = float(f["canonical_rt_dionex_min"])
            if abs(frt - q_rt) > drt:
                continue
            f_pks_list = feat_spec_peaks.get(fid, [])
            if q_specs and f_pks_list:
                # Prefer Core-vs-Core comparison when BOTH sides have Core_AHigh spectra!
                f_core = [x for x in f_pks_list if x[1]]
                q_core = [qs for qs in q_specs if qs["tier"] == "A_High" and not qs["conflict"]]
                use_f = f_core if (f_core and q_core) else f_pks_list
                use_q = q_core if (f_core and q_core) else q_specs

                max_c = -1.0
                for qs in use_q:
                    for fp, _, _ in use_f:
                        c50, _, _, _ = cosine_noprec(qs["peaks"], fp, q_mz, min_mz=50.0)
                        c85, _, _, _ = cosine_noprec(qs["peaks"], fp, q_mz, min_mz=85.0)
                        for v in (c50, c85):
                            if pd.notna(v) and v > max_c:
                                max_c = float(v)

                # Additional ~40 eV Core guard: if BOTH have ~40 eV Core spectra, require ~40 eV agreement >= 0.30!
                f_core40 = [x for x in f_core if x[2] in CE40_SET]
                q_core40 = [qs for qs in q_core if qs["ce"] in CE40_SET]
                ce40_ok = True
                if f_core40 and q_core40:
                    max_c40 = -1.0
                    for qs in q_core40:
                        for fp, _, _ in f_core40:
                            c50, _, _, _ = cosine_noprec(qs["peaks"], fp, q_mz, min_mz=50.0)
                            c85, _, _, _ = cosine_noprec(qs["peaks"], fp, q_mz, min_mz=85.0)
                            for v in (c50, c85):
                                if pd.notna(v) and v > max_c40:
                                    max_c40 = float(v)
                    if max_c40 < 0.30:
                        ce40_ok = False

                if max_c >= 0.50 and ce40_ok:
                    key = (1, -max_c, abs(fmz - q_mz) / q_mz * 1e6 + 20.0 * abs(frt - q_rt))
                    if best_key is None or key < best_key:
                        best_key, best_fid = key, fid
                else:
                    blocked = True
            else:
                key = (2, 0.0, abs(fmz - q_mz) / q_mz * 1e6 + 20.0 * abs(frt - q_rt))
                if best_key is None or key < best_key:
                    best_key, best_fid = key, fid
        return best_fid, (blocked and best_fid is None)

    n_mc_merged, n_mc_new, n_mc_specs = 0, 0, 0
    for cand in mc_candidates:
        cmz, crt = cand["mz"], cand["dionex_rt"]
        cont = cand["container"]

        # 1. SPLASH M0 exclusion check
        if is_splash_m0_pos(cmz, crt):
            splash_blocked_mc += 1
            continue

        # 2. Proactive Biological Lipid Decoy Pre-Screen!
        dec_hit = screen_spectra_vs_decoys(cand["specs"], cmz, decoy_records, decoy_mzs, ppm=10.0)
        prescreen_action = None
        prescreen_name = ""
        prescreen_formula = ""
        prescreen_smiles = ""
        prescreen_ik = ""
        prescreen_adduct = "[M+H]+"

        if dec_hit is not None:
            disp_cls, disp_reason = classify_lipid_prescreen_hit(cmz, dec_hit, cand["qe_fc"], cand["ex_fc"], cand["in_qehf_enr"])
            log_rec = {
                "container": cont, "mz": round(cmz, 5), "rt": round(crt, 3), "target_grade": cand["target_grade"],
                "qe_fc": round(cand["qe_fc"], 2) if pd.notna(cand["qe_fc"]) else None,
                "ex_fc": round(cand["ex_fc"], 2) if pd.notna(cand["ex_fc"]) else None,
                "decoy_id": dec_hit["decoy_id"], "decoy_name": dec_hit["decoy_name"],
                "lipid_group": dec_hit["lipid_group"], "cos85": dec_hit["cos85"], "cos50": dec_hit["cos50"],
                "disposition": disp_cls, "reason": disp_reason,
            }
            lipid_prescreen_log.append(log_rec)
            if disp_cls == "EXCLUDE_PLASMA_CARRYOVER":
                excluded_carryover_log.append(log_rec)
                continue
            elif disp_cls == "PROMOTE_WARN_ENDOGENOUS":
                prescreen_action = "WARN_QUANT_INTERFERENCE"
                clean_dname = re.sub(r"\s*CollisionEnergy:\S+", "", dec_hit["decoy_name"]).strip()
                prescreen_name = f"{clean_dname} (endogenous lipid mimic)"

        # Explicit curated recognition for Palmitamide (NAH 16:0, 256.2635) and Stearic acid [M-H2O+H]+ (267.2682)
        if abs(cmz - (palm_m + H_ION)) / cmz * 1e6 <= 10.0 and 5.0 <= crt <= 6.2:
            # Verify Palmitamide diagnostic peaks (60.045 / 88.076 / 57.070)
            has_amide = any(any(abs(m - 60.0449) <= 0.015 or abs(m - 88.0762) <= 0.015 for m, _ in sp["peaks"]) for sp in cand["specs"])
            if has_amide:
                prescreen_action = "WARN_QUANT_INTERFERENCE"
                prescreen_name = "Palmitamide (NAH 16:0)"
                prescreen_formula = palm_form
                prescreen_smiles = palm_smi
                prescreen_ik = palm_ik
                prescreen_adduct = "[M+H]+"
        elif abs(cmz - (stear_m - (2 * M_H + M_O) + H_ION)) / cmz * 1e6 <= 10.0 and 5.5 <= crt <= 9.5:
            prescreen_action = "WARN_QUANT_INTERFERENCE"
            prescreen_name = "Stearic acid (FA 18:0; in-source [M-H2O+H]+)"
            prescreen_formula = stear_form
            prescreen_smiles = stear_smi
            prescreen_ik = stear_ik
            prescreen_adduct = "[M-H2O+H]+"

        # 3. SI1 solvent overlap check
        solv_flag, solv_src = check_solvent_pos(cmz, crt)

        # 4. Cross-container merge check with Rule A2 MS2 guard!
        matched_fid, was_blocked = find_matching_pos_feature(cmz, crt, cand["specs"], ppm=10.0, drt=0.40)
        if was_blocked:
            ms2_merge_blocked_mc += 1

        if matched_fid is not None:
            fid = matched_fid
            f = feat_records[fid]
            f["containers_list"] = sort_containers(f["containers_list"].split(";") + [cont])
            for pl in cand["platforms"]:
                f["platforms_list"] = merge_semi(f["platforms_list"], pl)
            if pd.notna(cand["rt_qehf"]) and pd.isna(f["rt_qehf_min"]):
                f["rt_qehf_min"] = cand["rt_qehf"]
            if pd.notna(cand["rt_exploris"]) and (pd.isna(f["rt_exploris_min"]) or clean_str(f["rt_exploris_source"]) != "observed"):
                f["rt_exploris_min"] = cand["rt_exploris"]
                f["rt_exploris_source"] = "observed"
            if solv_flag:
                f["solvent_overlap_flag"] = True
                f["solvent_overlap_source"] = merge_semi(f["solvent_overlap_source"], solv_src)
            if prescreen_action == "WARN_QUANT_INTERFERENCE":
                f["is_endogenous_lipid_mimic"] = True
                f["recommended_action"] = "WARN_QUANT_INTERFERENCE"
                c_obj = comp_records[f["compound_id"]]
                c_obj["is_endogenous_lipid_mimic"] = True
                c_obj["recommended_action"] = "WARN_QUANT_INTERFERENCE"
                if not clean_str(c_obj["structural_name"]) and prescreen_name:
                    c_obj["structural_name"] = prescreen_name
                    if prescreen_formula:
                        c_obj["formula"] = prescreen_formula
                    if prescreen_smiles:
                        c_obj["smiles"] = prescreen_smiles
                        c_obj["inchikey"] = prescreen_ik
            n_mc_merged += 1
        else:
            fid = alloc_feat_id("Pos")
            cmp_id = alloc_cmp_id()
            if prescreen_action == "WARN_QUANT_INTERFERENCE":
                action = "WARN_QUANT_INTERFERENCE"
                is_endo = True
                sclass = "Endogenous lipid mimic (v0.2.0 prescreen)"
                alevel = "Audit_v0.2.0_MS2_Confirmed"
            elif solv_flag:
                action = "EXCLUDE_SOLVENT_BACKGROUND"
                is_endo = False
                sclass = "Solvent background contaminant (SI1 S1-S3)"
                alevel = "Solvent_Overlap_SI1"
            else:
                action = "EXCLUDE_UNANNOTATED_LEACHABLE"
                is_endo = False
                sclass = f"Unannotated {cont} leachable"
                alevel = "Unannotated"

            comp_records[cmp_id] = {
                "compound_id": cmp_id,
                "paper_ids": "",
                "polarities": "Pos",
                "n_ion_features": 1,
                "rep_mz": round(cmz, 5),
                "canonical_rt_dionex_min": round(crt, 3),
                "structural_name": prescreen_name,
                "formula": prescreen_formula,
                "smiles": prescreen_smiles,
                "inchikey": prescreen_ik,
                "chemical_class": sclass,
                "annotation_level": alevel,
                "keller2008_putative_note": "",
                "is_endogenous_lipid_mimic": is_endo,
                "solvent_overlap_flag": solv_flag,
                "recommended_action": action,
                "homologue_series_id": "",
                "homologue_step_name": "",
                "library_role": "PRIMARY_MS2_CORE" if cand["target_grade"] in ("A", "B") else "PRIMARY_MS2_EXTENDED",
                "in_original_paper": False,
                "paper_containers": "",
                "containers_list": cont,
                "n_containers": 1,
                "is_cross_container": False,
                "quality_grade": cand["target_grade"],
                "endogenous_analogue_status": ACTION_TO_ENDO_STATUS[action],
            }
            feat_records[fid] = {
                "feature_id": fid,
                "legacy_v013_feature_id": "",
                "compound_id": cmp_id,
                "polarity": "Pos",
                "source_origin": f"{cont}_2026_2Plat" if len(cand["platforms"]) >= 2 else f"{cont}_2026_Exploris_Gt1000_Rescue",
                "paper_id": "",
                "in_original_paper": False,
                "paper_containers": "",
                "known_adduct_parent_paper_id": "",
                "canonical_mz": round(cmz, 5),
                "paper_mz": np.nan,
                "charge": 1,
                "adduct": prescreen_adduct,
                "canonical_rt_dionex_min": round(crt, 3),
                "rt_bruker_min": np.nan,
                "rt_qehf_min": cand["rt_qehf"],
                "rt_agilent_min": np.nan,
                "rt_agilent_source": "",
                "rt_exploris_min": cand["rt_exploris"],
                "rt_exploris_source": "observed" if pd.notna(cand["rt_exploris"]) else "",
                "n_platforms_detected": len(cand["platforms"]),
                "platforms_list": ";".join(cand["platforms"]),
                "blank_evidence_tier": f"2026_BlankEnriched_{cand['blank_cov']}",
                "solvent_overlap_flag": solv_flag,
                "solvent_overlap_source": solv_src,
                "is_endogenous_lipid_mimic": is_endo,
                "recommended_action": action,
                "endogenous_analogue_status": ACTION_TO_ENDO_STATUS[action],
                "confidence_tier": "T1_Gold_MultiPlat" if cand["target_grade"] == "A" else ("T2_Verified_UBQ_or_MultiPlat" if cand["target_grade"] == "B" else "T3_SinglePlat_HighQual"),
                "n_spectra_total": 0,
                "n_spectra_AHigh": 0,
                "best_ms2_tier": "None",
                "ms2_conflict_flag": False,
                "library_role": "PRIMARY_MS2_CORE" if cand["target_grade"] in ("A", "B") else "PRIMARY_MS2_EXTENDED",
                "quality_grade": cand["target_grade"],
                "n_spectra_core_AHigh": 0,
                "n_spectra_extended": 0,
                "candidate_substatus": "Primary_Core_AHigh",
                "containers_list": cont,
                "n_containers": 1,
                "is_cross_container": False,
            }
            n_mc_new += 1

        # Record container evidence
        best_fc = cand["qe_fc"] if pd.notna(cand["qe_fc"]) else cand["ex_fc"]
        prev_fce = fce_map.get((fid, cont))
        if prev_fce is None or GRADE_RANK[cand["target_grade"]] > GRADE_RANK[prev_fce["best_ms2_grade_in_container"]]:
            fce_map[(fid, cont)] = {
                "feature_id": fid,
                "container": cont,
                "in_container_paper": False,
                "container_paper_id": "",
                "n_platforms_in_container": len(cand["platforms"]),
                "platforms_in_container": ";".join(cand["platforms"]),
                "blank_fc": round(float(best_fc), 2) if pd.notna(best_fc) else np.nan,
                "n_replicates": int(cand["n_reps"]),
                "blank_coverage": cand["blank_cov"],
                "has_ms2": True,
                "best_ms2_grade_in_container": cand["target_grade"],
            }

        # Attach sanitized spectra (avoid duplicating identical (fid, inst, ce, cont)).
        # Sort candidate spectra deterministically so the best spectrum per key wins:
        # prefer within <=0.40 min of canon_rt, higher tier, non-conflicted, closest dionex_rt
        # to canon_rt, then highest max_ms2_bp (prevents dropping the RT-anchor sHCD40 scan).
        f_tgt = feat_records[fid]
        canon_mz = float(f_tgt["canonical_mz"])
        canon_rt = float(f_tgt["canonical_rt_dionex_min"])
        existing_keys = {(s["feature_id"], s["instrument"], s["collision_energy"], s["containers_list"]) for s in spec_records if s["feature_id"] == fid}

        ordered_specs = sorted(
            cand["specs"],
            key=lambda sp: (
                0 if abs(sp["dionex_rt"] - canon_rt) <= 0.40 else 1,
                -TIER_RANK.get(sp["tier"], 0),
                1 if bool(sp["conflict"]) else 0,
                round(abs(sp["dionex_rt"] - canon_rt), 3),
                -float(sp["bp"]),
                -float(sp["pur"]),
                -float(sp["snr"]),
                sp["src_id"],
            ),
        )

        for sp in ordered_specs:
            skey = (fid, sp["inst"], sp["ce"], cont)
            if skey in existing_keys:
                continue
            # Enforce |dRT| <= 0.40m for Core_AHigh (demote to B4_OffRT if > 0.40m from merged canonical RT!)
            tier_s = sp["tier"]
            if tier_s == "A_High" and abs(sp["dionex_rt"] - canon_rt) > 0.40:
                tier_s = "B4_OffRT"
            # Re-sanitize against min(canon_mz, obs_mz) so 0 peaks exceed PRECURSORMZ+2.0 Da!
            pks = sanitize_v020(sp["peaks"], min(canon_mz, sp["obs_mz"]), instrument=sp["inst"])
            if not pks:
                continue
            existing_keys.add(skey)
            qc = spectrum_qc_metrics(pks, sp["obs_mz"])
            if tier_s == "A_High" and (qc["n_peaks"] < 2 or qc["n_np5"] < 2 or qc["fmd"] >= 3 or qc["is_59_dom"]):
                tier_s = "B2_LowFrag" if qc["n_np5"] < 2 else "C_LowSignal"
            spec_records.append({
                "spectrum_id": alloc_spec_id(),
                "feature_id": fid,
                "polarity": "Pos",
                "instrument": sp["inst"],
                "analyzer_type": sp["analyzer"],
                "acq_mode": sp["acq"],
                "collision_energy": sp["ce"],
                "precursor_mz": round(canon_mz, 5),
                "obs_prec_mz": round(sp["obs_mz"], 5),
                "prec_offset_ppm": round((sp["obs_mz"] - canon_mz) / canon_mz * 1e6, 2),
                "obs_rt_min": round(sp["obs_rt"], 3),
                "dionex_rt_min": round(sp["dionex_rt"], 3),
                "quality_tier": tier_s,
                "spec_quality": TIER_TO_SPEC_QUALITY[tier_s],
                "precursor_purity": sp["pur"],
                "ms2_snr": sp["snr"],
                "max_ms2_bp": sp["bp"],
                "low_mass_cutoff_da": 50.0,
                "precursor_int_frac": qc["prec_frac"],
                "precursor_iso_frac": qc["prec_iso_frac"],
                "n_peaks": qc["n_peaks"],
                "n_non_prec_gt5pct": qc["n_np5"],
                "source_spectrum_id": sp["src_id"],
                "peaks_json": json.dumps(pks),
                "cross_plat_ms2_max_cos": sp["xcos"],
                "ms2_conflict_flag": bool(sp["conflict"]),
                "is_primary_representative": False,
                "recommended_action": f_tgt["recommended_action"],
                "containers_list": cont,
                "rt_extrapolated_gt25m": bool(sp["rt_extrap"]),
            })
            if tier_s in EXTENDED_TIERS:
                is_c = (tier_s == "A_High") and (not bool(sp["conflict"]))
                feat_spec_peaks.setdefault(fid, []).append((pks, is_c, sp["ce"]))
            n_mc_specs += 1

    print(
        f"Stage 3A (MS2) complete: merged={n_mc_merged}, new={n_mc_new}, specs_added={n_mc_specs}, "
        f"ms2_merge_blocked={ms2_merge_blocked_mc}, splash_blocked={splash_blocked_mc}, "
        f"lipid_prescreen_hits={len(lipid_prescreen_log)}, carryover_excluded={len(excluded_carryover_log)}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # STAGE 3B: Rule A3 — Lean Grade D MS1 Candidate Pool (Fisher & Axygen)
    #   Admit pure-MS1 ONLY if:
    #     (a) Cross-container (>=2 containers, incl. attaching container evidence to existing features), OR
    #     (b) Strict 2-platform high-confidence (EX FC>=10 & n_sets>=3 AND QE FC>=10)!
    # ------------------------------------------------------------------
    print("\n--- Stage 3B: Applying Rule A3 for lean Fisher/Axygen Grade D MS1 candidate pool ---", flush=True)
    # Build sibling MS1 indexes to detect Fisher <-> Axygen cross-container MS1 overlap
    sibling_idx = {}
    for c_name, df_p in container_ms1_pools.items():
        if len(df_p):
            sibling_idx[c_name] = fast_mz_rt_index(df_p["mz"].values.astype(float), df_p["rt"].values.astype(float))
        else:
            sibling_idx[c_name] = (np.empty(0, dtype=int), np.empty(0), np.empty(0))

    # Build fast index of ALL current Pos features
    pos_fids = [fid for fid, f in feat_records.items() if f["polarity"] == "Pos"]
    pos_mzs = np.array([float(feat_records[fid]["canonical_mz"]) for fid in pos_fids], dtype=np.float64)
    pos_rts = np.array([float(feat_records[fid]["canonical_rt_dionex_min"]) for fid in pos_fids], dtype=np.float64)
    pos_feat_idx = fast_mz_rt_index(pos_mzs, pos_rts)

    # Track newly added Grade D features (to deduplicate Fisher <-> Axygen Grade D cleanly!)
    new_ms1_fids = []
    n_ms1_attached_existing, n_ms1_added_xc, n_ms1_added_10x = 0, 0, 0

    for cont in ("Fisher", "Axygen"):
        other = "Axygen" if cont == "Fisher" else "Fisher"
        df_p = container_ms1_pools[cont]
        if len(df_p) == 0:
            continue
        for _, r in df_p.iterrows():
            mz, rt = float(r["mz"]), float(r["rt"])
            if is_splash_m0_pos(mz, rt):
                continue

            # Check if matches existing Pos feature (Eppendorf/Corning/MS2 Fisher/Axygen) within <=10 ppm & <=0.40m
            hits = query_mz_rt(mz, rt, pos_feat_idx, ppm=10.0, drt=0.40)
            if len(hits) > 0:
                best_i = hits[np.argmin(np.abs(pos_mzs[hits] - mz) / mz * 1e6 + 20.0 * np.abs(pos_rts[hits] - rt))]
                fid = pos_fids[best_i]
                f = feat_records[fid]
                f["containers_list"] = sort_containers(f["containers_list"].split(";") + [cont])
                f["platforms_list"] = merge_semi(f["platforms_list"], "Thermo_QExactive_HF;Thermo_Exploris240")
                if pd.isna(f["rt_qehf_min"]):
                    f["rt_qehf_min"] = round(rt, 3)
                if pd.isna(f["rt_exploris_min"]):
                    f["rt_exploris_min"] = round(float(r["ex_rt_obs"]), 3)
                    f["rt_exploris_source"] = "observed"
                if (fid, cont) not in fce_map:
                    fc_val = float(r["qe_fc"]) if pd.notna(r["qe_fc"]) else float(r["ex_fc"])
                    fce_map[(fid, cont)] = {
                        "feature_id": fid,
                        "container": cont,
                        "in_container_paper": False,
                        "container_paper_id": "",
                        "n_platforms_in_container": 2,
                        "platforms_in_container": "Thermo_QExactive_HF;Thermo_Exploris240",
                        "blank_fc": round(fc_val, 2),
                        "n_replicates": int(r["ex_nsets"]),
                        "blank_coverage": clean_str(r["qe_cov"]),
                        "has_ms2": False,
                        "best_ms2_grade_in_container": "D",
                    }
                    n_ms1_attached_existing += 1
                continue

            # Not in existing MS2/Eppendorf/Corning features -> check Rule A3 eligibility:
            # (a) Cross-container Fisher <-> Axygen OR (b) strict_10x (EX FC>=10 & n_sets>=3 AND QE FC>=10)
            in_sibling = len(query_mz_rt(mz, rt, sibling_idx[other], ppm=10.0, drt=0.40)) > 0
            if not (in_sibling or bool(r["strict_10x"])):
                continue

            # Check if matches an already-added Grade D feature (e.g. Axygen matching Fisher Grade D within 10ppm & 0.40m!)
            matched_new = None
            for nfid in new_ms1_fids:
                nf = feat_records[nfid]
                if abs(nf["canonical_mz"] - mz) / mz * 1e6 <= 10.0 and abs(nf["canonical_rt_dionex_min"] - rt) <= 0.40:
                    matched_new = nfid
                    break
            if matched_new is not None:
                nf = feat_records[matched_new]
                nf["containers_list"] = sort_containers(nf["containers_list"].split(";") + [cont])
                if (matched_new, cont) not in fce_map:
                    fc_val = float(r["qe_fc"]) if pd.notna(r["qe_fc"]) else float(r["ex_fc"])
                    fce_map[(matched_new, cont)] = {
                        "feature_id": matched_new,
                        "container": cont,
                        "in_container_paper": False,
                        "container_paper_id": "",
                        "n_platforms_in_container": 2,
                        "platforms_in_container": "Thermo_QExactive_HF;Thermo_Exploris240",
                        "blank_fc": round(fc_val, 2),
                        "n_replicates": int(r["ex_nsets"]),
                        "blank_coverage": clean_str(r["qe_cov"]),
                        "has_ms2": False,
                        "best_ms2_grade_in_container": "D",
                    }
                continue

            solv_flag, solv_src = check_solvent_pos(mz, rt)
            action = "EXCLUDE_SOLVENT_BACKGROUND" if solv_flag else "EXCLUDE_UNANNOTATED_LEACHABLE"
            fid = alloc_feat_id("Pos")
            cmp_id = alloc_cmp_id()
            comp_records[cmp_id] = {
                "compound_id": cmp_id,
                "paper_ids": "",
                "polarities": "Pos",
                "n_ion_features": 1,
                "rep_mz": round(mz, 5),
                "canonical_rt_dionex_min": round(rt, 3),
                "structural_name": "",
                "formula": "",
                "smiles": "",
                "inchikey": "",
                "chemical_class": "Solvent background contaminant (SI1 S1-S3)" if solv_flag else f"Unannotated {cont} MS1 candidate",
                "annotation_level": "Solvent_Overlap_SI1" if solv_flag else "Unannotated",
                "keller2008_putative_note": "",
                "is_endogenous_lipid_mimic": False,
                "solvent_overlap_flag": solv_flag,
                "recommended_action": action,
                "homologue_series_id": "",
                "homologue_step_name": "",
                "library_role": "CANDIDATE_MS1_POOL",
                "in_original_paper": False,
                "paper_containers": "",
                "containers_list": cont,
                "n_containers": 1,
                "is_cross_container": False,
                "quality_grade": "D",
                "endogenous_analogue_status": ACTION_TO_ENDO_STATUS[action],
            }
            feat_records[fid] = {
                "feature_id": fid,
                "legacy_v013_feature_id": "",
                "compound_id": cmp_id,
                "polarity": "Pos",
                "source_origin": f"{cont}_2026_MS1_CrossContainer" if in_sibling else f"{cont}_2026_MS1_Strict10x",
                "paper_id": "",
                "in_original_paper": False,
                "paper_containers": "",
                "known_adduct_parent_paper_id": "",
                "canonical_mz": round(mz, 5),
                "paper_mz": np.nan,
                "charge": 1,
                "adduct": "[M+H]+",
                "canonical_rt_dionex_min": round(rt, 3),
                "rt_bruker_min": np.nan,
                "rt_qehf_min": round(rt, 3),
                "rt_agilent_min": np.nan,
                "rt_agilent_source": "",
                "rt_exploris_min": round(float(r["ex_rt_obs"]), 3),
                "rt_exploris_source": "observed",
                "n_platforms_detected": 2,
                "platforms_list": "Thermo_QExactive_HF;Thermo_Exploris240",
                "blank_evidence_tier": f"2026_MS1_2Plat_{clean_str(r['qe_cov'])}",
                "solvent_overlap_flag": solv_flag,
                "solvent_overlap_source": solv_src,
                "is_endogenous_lipid_mimic": False,
                "recommended_action": action,
                "endogenous_analogue_status": ACTION_TO_ENDO_STATUS[action],
                "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
                "n_spectra_total": 0,
                "n_spectra_AHigh": 0,
                "best_ms2_tier": "None",
                "ms2_conflict_flag": False,
                "library_role": "CANDIDATE_MS1_POOL",
                "quality_grade": "D",
                "n_spectra_core_AHigh": 0,
                "n_spectra_extended": 0,
                "candidate_substatus": "MS1_Only",
                "containers_list": cont,
                "n_containers": 1,
                "is_cross_container": False,
            }
            fc_val = float(r["qe_fc"]) if pd.notna(r["qe_fc"]) else float(r["ex_fc"])
            fce_map[(fid, cont)] = {
                "feature_id": fid,
                "container": cont,
                "in_container_paper": False,
                "container_paper_id": "",
                "n_platforms_in_container": 2,
                "platforms_in_container": "Thermo_QExactive_HF;Thermo_Exploris240",
                "blank_fc": round(fc_val, 2),
                "n_replicates": int(r["ex_nsets"]),
                "blank_coverage": clean_str(r["qe_cov"]),
                "has_ms2": False,
                "best_ms2_grade_in_container": "D",
            }
            new_ms1_fids.append(fid)
            if in_sibling:
                n_ms1_added_xc += 1
            else:
                n_ms1_added_10x += 1

    print(f"Stage 3B complete: attached_to_existing={n_ms1_attached_existing}, new_cross_container_D={n_ms1_added_xc}, new_strict10x_D={n_ms1_added_10x}", flush=True)

    # ------------------------------------------------------------------
    # STAGE 4: Deduplicate (feature_id, instrument, acq_mode, collision_energy),
    #          Connected-Component Conflict Detection, Quality Grade A/B/C/D,
    #          Compound/Feature/Spectrum Sync & Strict Precedence
    # ------------------------------------------------------------------
    print("\n--- Stage 4: Spectrum dedup, connected-component conflict check, quality_grade (A/B/C/D), rollups ---", flush=True)

    # 4A. Deduplicate spectra strictly on (feature_id, instrument, acq_mode, collision_energy)!
    #     - Always keep LCAT_E_SPEC_* on tie/exact-key match (100% v0.1.3 spectrum_id preservation).
    #     - Otherwise pick best by (TIER_RANK, ~conflict, purity, snr, bp) and join containers_list.
    dedup_buckets = {}
    for sr in spec_records:
        k = (sr["feature_id"], sr["instrument"], sr["acq_mode"], sr["collision_energy"])
        dedup_buckets.setdefault(k, []).append(sr)

    deduped_specs = []
    n_spec_deduped = 0
    for k, grp_list in dedup_buckets.items():
        if len(grp_list) == 1:
            deduped_specs.append(grp_list[0])
            continue
        n_spec_deduped += len(grp_list) - 1
        all_conts = sort_containers([c for r in grp_list for c in clean_str(r["containers_list"]).split(";")])
        # Always preserve LCAT_E_SPEC_* if present; else pick highest-quality representative
        epp_rows = [r for r in grp_list if str(r["spectrum_id"]).startswith("LCAT_E_SPEC_")]
        if epp_rows:
            winner = epp_rows[0]
        else:
            winner = max(
                grp_list,
                key=lambda r: (
                    TIER_RANK.get(r["quality_tier"], 0),
                    0 if bool(r["ms2_conflict_flag"]) else 1,
                    float(r["precursor_purity"]) if pd.notna(r["precursor_purity"]) else 0.0,
                    float(r["ms2_snr"]) if pd.notna(r["ms2_snr"]) else 0.0,
                    float(r["max_ms2_bp"]) if pd.notna(r["max_ms2_bp"]) else 0.0,
                ),
            )
        winner["containers_list"] = all_conts
        deduped_specs.append(winner)
    print(f"  Deduplicated {n_spec_deduped} cross-container duplicate (fid, inst, acq, ce) spectra -> {len(deduped_specs)} unique spectra", flush=True)

    spec_df_out = pd.DataFrame(deduped_specs)
    spec_df_out["ms2_conflict_flag"] = spec_df_out["ms2_conflict_flag"].astype(bool)
    spec_df_out["is_primary_representative"] = False

    def ce_regime(ce_str):
        """Map collision energy label to its comparable energy regime ('CE20', 'CE40', 'CE60', or 'OTHER')."""
        if ce_str in CE20_SET:
            return "CE20"
        if ce_str in CE40_SET:
            return "CE40"
        if ce_str == "CID60":
            return "CE60"
        return "OTHER"

    def flag_connected_component_splits(idx_list, pks_cache, pmz):
        """Partition idx_list into connected components (edge if max(cos50, cos85) >= 0.30 across any pair).
        Flag minority component(s) (or ALL on tie) as ms2_conflict_flag=True only when the component
        actually disagrees with another component sharing a compatible CE regime on a different
        instrument (prevents false low-CE vs high-CE cross-platform conflicts). Returns n_flagged."""
        if len(idx_list) < 2:
            return 0
        inst_set = {spec_df_out.at[i, "instrument"] for i in idx_list}
        if len(inst_set) < 2:
            return 0
        adj = {i: set() for i in idx_list}
        for a_i in range(len(idx_list)):
            i = idx_list[a_i]
            for b_i in range(a_i + 1, len(idx_list)):
                j = idx_list[b_i]
                c50, _, _, _ = cosine_noprec(pks_cache[i], pks_cache[j], pmz, min_mz=50.0)
                c85, _, _, _ = cosine_noprec(pks_cache[i], pks_cache[j], pmz, min_mz=85.0)
                best_pair = max([v for v in (c50, c85) if pd.notna(v)], default=0.0)
                if best_pair >= 0.30:
                    adj[i].add(j)
                    adj[j].add(i)
        seen, comps = set(), []
        for node in idx_list:
            if node in seen:
                continue
            q, cc = [node], []
            seen.add(node)
            while q:
                cur = q.pop()
                cc.append(cur)
                for nb in adj[cur]:
                    if nb not in seen:
                        seen.add(nb)
                        q.append(nb)
            comps.append(cc)
        if len(comps) < 2:
            return 0

        def has_comparable_cross_inst(cc_a, cc_b):
            """True iff cc_a and cc_b contain spectra from different instruments in the same CE regime."""
            for x in cc_a:
                rx = ce_regime(spec_df_out.at[x, "collision_energy"])
                ix = spec_df_out.at[x, "instrument"]
                for y in cc_b:
                    if spec_df_out.at[y, "instrument"] != ix and ce_regime(spec_df_out.at[y, "collision_energy"]) == rx:
                        return True
            return False

        # Rank components by (distinct instrument count, spectrum count)
        ranks = [(len({spec_df_out.at[x, "instrument"] for x in cc}), len(cc)) for cc in comps]
        max_r = max(ranks)
        n_max = sum(1 for r in ranks if r == max_r)
        n_flg = 0
        if n_max >= 2:
            for ci, cc in enumerate(comps):
                if any(has_comparable_cross_inst(cc, comps[cj]) for cj in range(len(comps)) if cj != ci):
                    for x in cc:
                        spec_df_out.at[x, "ms2_conflict_flag"] = True
                        n_flg += 1
        else:
            for ci, (cc, rk) in enumerate(zip(comps, ranks)):
                if rk < max_r and any(has_comparable_cross_inst(cc, comps[cj]) for cj in range(len(comps)) if cj != ci):
                    for x in cc:
                        spec_df_out.at[x, "ms2_conflict_flag"] = True
                        n_flg += 1
        return n_flg

    n_cc_flagged = 0
    for fid, grp in spec_df_out.groupby("feature_id"):
        ah = grp[(grp["quality_tier"] == "A_High") & (~spec_df_out.loc[grp.index, "ms2_conflict_flag"])]
        insts = ah["instrument"].unique()
        if len(insts) >= 2 and any(c != "Eppendorf" for c in ah["containers_list"].unique()):
            pmz = float(feat_records[fid]["canonical_mz"])
            pks_cache = {i: json.loads(spec_df_out.at[i, "peaks_json"]) for i in ah.index}
            # 1) Connected-component check on ~40 eV Core_AHigh spectra first
            ah40_idx = [i for i in ah.index if spec_df_out.at[i, "collision_energy"] in CE40_SET]
            n_cc_flagged += flag_connected_component_splits(ah40_idx, pks_cache, pmz)
            # Cascade if ALL ah40 conflicted
            if len(ah40_idx) >= 2 and all(bool(spec_df_out.at[i, "ms2_conflict_flag"]) for i in ah40_idx):
                for i in ah.index:
                    spec_df_out.at[i, "ms2_conflict_flag"] = True
            # 2) Connected-component check across ALL remaining unflagged Core_AHigh spectra
            #    (cross-CE splits without a compatible-regime peer are guarded inside flag_connected_component_splits)
            rem_idx = [i for i in ah.index if not bool(spec_df_out.at[i, "ms2_conflict_flag"])]
            n_cc_flagged += flag_connected_component_splits(rem_idx, pks_cache, pmz)
            # 3) Update cross_plat_ms2_max_cos among remaining clean Core_AHigh spectra.
            #    Guard cross-CE comparisons: do NOT flag a low-CE (CE20_SET) or cross-CE spectrum
            #    merely because its cosine against a different instrument's incompatible CE regime
            #    is < 0.30 (and clear cross_plat_ms2_max_cos to NaN instead of storing an unflagged <0.30).
            clean_ah40_insts = {
                spec_df_out.at[i, "instrument"]
                for i in ah40_idx
                if not bool(spec_df_out.at[i, "ms2_conflict_flag"])
            }
            ce40_agreed = len(clean_ah40_insts) >= 2
            rem_idx = [i for i in ah.index if not bool(spec_df_out.at[i, "ms2_conflict_flag"])]
            for i in rem_idx:
                inst_i = spec_df_out.at[i, "instrument"]
                ce_i = spec_df_out.at[i, "collision_energy"]
                reg_i = ce_regime(ce_i)
                best_c = -1.0
                has_same_reg_other = False
                for j in rem_idx:
                    if spec_df_out.at[j, "instrument"] == inst_i:
                        continue
                    if ce_regime(spec_df_out.at[j, "collision_energy"]) == reg_i:
                        has_same_reg_other = True
                    c50, _, _, _ = cosine_noprec(pks_cache[i], pks_cache[j], pmz, min_mz=50.0)
                    c85, _, _, _ = cosine_noprec(pks_cache[i], pks_cache[j], pmz, min_mz=85.0)
                    for v in (c50, c85):
                        if pd.notna(v) and v > best_c:
                            best_c = float(v)
                if best_c >= 0:
                    if best_c >= 0.30:
                        spec_df_out.at[i, "cross_plat_ms2_max_cos"] = round(best_c, 4)
                    elif has_same_reg_other:
                        spec_df_out.at[i, "cross_plat_ms2_max_cos"] = round(best_c, 4)
                        spec_df_out.at[i, "ms2_conflict_flag"] = True
                    elif ce40_agreed and ce_i in CE20_SET:
                        # CE40_SET spectra already agree across instruments; low-CE divergence
                        # against another instrument's high-CE spectrum is not a conflict.
                        spec_df_out.at[i, "cross_plat_ms2_max_cos"] = np.nan
                    else:
                        # Incompatible energy regimes only (e.g. 1-vs-1 low-CE vs high-CE): do not
                        # trigger a false cross-platform conflict or leave an unflagged <0.30 score.
                        spec_df_out.at[i, "cross_plat_ms2_max_cos"] = np.nan

        # Select primary representative strictly from non-conflicted A_High
        cand_clean = grp[(grp["quality_tier"] == "A_High") & (~spec_df_out.loc[grp.index, "ms2_conflict_flag"])]
        if len(cand_clean) > 0:
            best_i = max(
                cand_clean.index,
                key=lambda i: (
                    float(spec_df_out.at[i, "cross_plat_ms2_max_cos"]) if pd.notna(spec_df_out.at[i, "cross_plat_ms2_max_cos"]) else -1.0,
                    float(spec_df_out.at[i, "precursor_purity"]) if pd.notna(spec_df_out.at[i, "precursor_purity"]) else 0.0,
                    float(spec_df_out.at[i, "ms2_snr"]) if pd.notna(spec_df_out.at[i, "ms2_snr"]) else 0.0,
                ),
            )
            spec_df_out.at[best_i, "is_primary_representative"] = True
    print(f"  Connected-component conflict check flagged: {n_cc_flagged} minority/split spectra", flush=True)

    # Sync feature-level counts, platforms_list, quality_grade (A/B/C/D), library_role
    spec_by_fid = {fid: grp for fid, grp in spec_df_out.groupby("feature_id")}
    for fid, f in feat_records.items():
        grp = spec_by_fid.get(fid)
        cur_plats = [p for p in clean_str(f["platforms_list"]).split(";") if p]
        if grp is not None and len(grp) > 0:
            for inst in grp["instrument"].unique():
                if inst and inst not in cur_plats:
                    cur_plats.append(inst)
            core_sub = grp[(grp["quality_tier"] == "A_High") & (~grp["ms2_conflict_flag"])]
            ext_sub = grp[grp["quality_tier"].isin(EXTENDED_TIERS)]
            n_tot = len(grp)
            n_a = int((grp["quality_tier"] == "A_High").sum())
            n_core = len(core_sub)
            n_ext = len(ext_sub)
            n_core_insts = int(core_sub["instrument"].nunique()) if n_core > 0 else 0
            best_t = max(grp["quality_tier"], key=lambda t: TIER_RANK.get(t, 0))
            has_conf = bool(grp["ms2_conflict_flag"].any())
        else:
            n_tot = n_a = n_core = n_ext = n_core_insts = 0
            best_t = "None"
            has_conf = False

        # Ensure observed RT columns are synced into platforms_list
        for rcol, scol, pname in [
            ("rt_bruker_min", None, "Bruker_maXisII"),
            ("rt_qehf_min", None, "Thermo_QExactive_HF"),
            ("rt_agilent_min", "rt_agilent_source", "Agilent_6546_QTOF"),
            ("rt_exploris_min", "rt_exploris_source", "Thermo_Exploris240"),
        ]:
            if pd.notna(f[rcol]) and (scol is None or clean_str(f[scol]) == "observed"):
                if pname not in cur_plats:
                    cur_plats.append(pname)

        f["platforms_list"] = ";".join(cur_plats)
        f["n_platforms_detected"] = len(cur_plats)
        f["n_spectra_total"] = n_tot
        f["n_spectra_AHigh"] = n_a
        f["n_spectra_core_AHigh"] = n_core
        f["n_spectra_extended"] = n_ext
        f["best_ms2_tier"] = best_t
        f["ms2_conflict_flag"] = has_conf

        # Strict 3-dimension quality_grade -> library_role mapping!
        if n_core_insts >= 2:
            f["quality_grade"] = "A"
            f["library_role"] = "PRIMARY_MS2_CORE"
            f["candidate_substatus"] = "Primary_Core_GradeA_MultiPlat"
        elif n_core >= 1:
            f["quality_grade"] = "B"
            f["library_role"] = "PRIMARY_MS2_CORE"
            f["candidate_substatus"] = "Primary_Core_GradeB_SinglePlatHigh"
        elif n_ext >= 1:
            f["quality_grade"] = "C"
            f["library_role"] = "PRIMARY_MS2_EXTENDED"
            f["candidate_substatus"] = "Primary_Extended_GradeC_Caveat"
        else:
            f["quality_grade"] = "D"
            f["library_role"] = "CANDIDATE_MS1_POOL"
            f["candidate_substatus"] = "MS1_Only" if n_tot == 0 else "C_LowSignal_Only"

        # Update container counts & flags
        cl = sort_containers(f["containers_list"].split(";"))
        f["containers_list"] = cl
        c_list = [x for x in cl.split(";") if x]
        f["n_containers"] = len(c_list)
        f["is_cross_container"] = len(c_list) >= 2
        f["in_original_paper"] = bool(clean_str(f["paper_id"]))
        f["paper_containers"] = sort_containers(f["paper_containers"].split(";")) if f["in_original_paper"] else ""

        # Sync per-container evidence best_ms2_grade_in_container
        for cname in c_list:
            if (fid, cname) not in fce_map:
                fce_map[(fid, cname)] = {
                    "feature_id": fid, "container": cname, "in_container_paper": False,
                    "container_paper_id": "", "n_platforms_in_container": f["n_platforms_detected"],
                    "platforms_in_container": f["platforms_list"], "blank_fc": np.nan,
                    "n_replicates": f["n_platforms_detected"], "blank_coverage": clean_str(f["blank_evidence_tier"]),
                    "has_ms2": False, "best_ms2_grade_in_container": "D",
                }
            if grp is not None:
                c_grp = grp[grp["containers_list"].str.contains(cname, na=False)]
                c_core = c_grp[(c_grp["quality_tier"] == "A_High") & (~c_grp["ms2_conflict_flag"])]
                c_ext = c_grp[c_grp["quality_tier"].isin(EXTENDED_TIERS)]
                fce_map[(fid, cname)]["has_ms2"] = len(c_ext) > 0
                if len(c_core) > 0 and c_core["instrument"].nunique() >= 2:
                    fce_map[(fid, cname)]["best_ms2_grade_in_container"] = "A"
                elif len(c_core) > 0:
                    fce_map[(fid, cname)]["best_ms2_grade_in_container"] = "B"
                elif len(c_ext) > 0:
                    fce_map[(fid, cname)]["best_ms2_grade_in_container"] = "C"
                else:
                    fce_map[(fid, cname)]["best_ms2_grade_in_container"] = "D"

    # Roll up compound-level properties & enforce strict action consistency (compounds == features == spectra)
    feats_by_cid = {}
    for fid, f in feat_records.items():
        feats_by_cid.setdefault(f["compound_id"], []).append(f)

    # Drop any orphaned compounds if none left
    active_cids = [cid for cid in comp_records if cid in feats_by_cid]
    for cid in active_cids:
        flist = feats_by_cid[cid]
        c = comp_records[cid]
        c["n_ion_features"] = len(flist)
        c["polarities"] = ";".join(sorted({f["polarity"] for f in flist}))
        c["paper_ids"] = ";".join(sorted({p for f in flist for p in clean_str(f["paper_id"]).split(";") if p}))
        c["in_original_paper"] = bool(c["paper_ids"])
        c["paper_containers"] = sort_containers([pc for f in flist for pc in clean_str(f["paper_containers"]).split(";") if pc])
        c["containers_list"] = sort_containers([cn for f in flist for cn in clean_str(f["containers_list"]).split(";") if cn])
        c["n_containers"] = len([x for x in c["containers_list"].split(";") if x])
        c["is_cross_container"] = c["n_containers"] >= 2
        c["quality_grade"] = max((f["quality_grade"] for f in flist), key=lambda g: GRADE_RANK[g])
        c["library_role"] = max((f["library_role"] for f in flist), key=lambda r: ROLE_RANK[r])
        c["solvent_overlap_flag"] = any(bool(f["solvent_overlap_flag"]) for f in flist)
        c["is_endogenous_lipid_mimic"] = bool(c["is_endogenous_lipid_mimic"]) or any(bool(f["is_endogenous_lipid_mimic"]) for f in flist)

        # Strict action precedence across compound & its features: WARN > EXOG > SOLV > UNANN
        all_acts = [c["recommended_action"]] + [f["recommended_action"] for f in flist]
        if c["is_endogenous_lipid_mimic"]:
            all_acts.append("WARN_QUANT_INTERFERENCE")
        if c["solvent_overlap_flag"]:
            all_acts.append("EXCLUDE_SOLVENT_BACKGROUND")
        best_act = max(all_acts, key=lambda a: ACTION_PRECEDENCE[a])
        c["recommended_action"] = best_act
        c["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[best_act]
        for f in flist:
            f["recommended_action"] = best_act
            f["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[best_act]
            f["is_endogenous_lipid_mimic"] = (best_act == "WARN_QUANT_INTERFERENCE")

    # Propagate final action onto spectra
    spec_df_out["recommended_action"] = [feat_records[fid]["recommended_action"] for fid in spec_df_out["feature_id"]]

    # Assemble clean ordered DataFrames
    comp_cols = [
        "compound_id", "paper_ids", "in_original_paper", "paper_containers",
        "containers_list", "n_containers", "is_cross_container",
        "polarities", "n_ion_features", "rep_mz", "canonical_rt_dionex_min",
        "structural_name", "formula", "smiles", "inchikey", "chemical_class",
        "annotation_level", "keller2008_putative_note",
        "is_endogenous_lipid_mimic", "solvent_overlap_flag",
        "endogenous_analogue_status", "recommended_action",
        "homologue_series_id", "homologue_step_name",
        "quality_grade", "library_role",
    ]
    feat_cols = [
        "feature_id", "legacy_v013_feature_id", "compound_id", "polarity",
        "source_origin", "paper_id", "in_original_paper", "paper_containers",
        "containers_list", "n_containers", "is_cross_container",
        "known_adduct_parent_paper_id", "canonical_mz", "paper_mz", "charge", "adduct",
        "canonical_rt_dionex_min", "rt_bruker_min", "rt_qehf_min",
        "rt_agilent_min", "rt_agilent_source", "rt_exploris_min", "rt_exploris_source",
        "n_platforms_detected", "platforms_list", "blank_evidence_tier",
        "solvent_overlap_flag", "solvent_overlap_source",
        "is_endogenous_lipid_mimic", "endogenous_analogue_status", "recommended_action",
        "confidence_tier", "n_spectra_total", "n_spectra_AHigh", "best_ms2_tier",
        "ms2_conflict_flag", "quality_grade", "library_role",
        "n_spectra_core_AHigh", "n_spectra_extended", "candidate_substatus",
    ]
    spec_cols = [
        "spectrum_id", "feature_id", "polarity", "containers_list",
        "instrument", "analyzer_type", "acq_mode", "collision_energy",
        "precursor_mz", "obs_prec_mz", "prec_offset_ppm",
        "obs_rt_min", "dionex_rt_min", "rt_extrapolated_gt25m",
        "quality_tier", "spec_quality", "precursor_purity",
        "ms2_snr", "max_ms2_bp", "low_mass_cutoff_da",
        "precursor_int_frac", "precursor_iso_frac", "n_peaks", "n_non_prec_gt5pct",
        "source_spectrum_id", "peaks_json", "cross_plat_ms2_max_cos",
        "ms2_conflict_flag", "is_primary_representative", "recommended_action",
    ]
    fce_cols = [
        "feature_id", "container", "in_container_paper", "container_paper_id",
        "n_platforms_in_container", "platforms_in_container",
        "blank_fc", "n_replicates", "blank_coverage",
        "has_ms2", "best_ms2_grade_in_container",
    ]

    comp_df_out = pd.DataFrame([comp_records[cid] for cid in active_cids])[comp_cols].reset_index(drop=True)
    feat_df_out = pd.DataFrame(list(feat_records.values()))[feat_cols].reset_index(drop=True)
    spec_df_out = spec_df_out[spec_cols].reset_index(drop=True)
    quar_df_out = pd.DataFrame(quar_records).reset_index(drop=True)
    fce_df_out = pd.DataFrame(list(fce_map.values()))[fce_cols].sort_values(["feature_id", "container"]).reset_index(drop=True)

    primary_df_out = feat_df_out[feat_df_out["quality_grade"].isin(["A", "B", "C"])].copy().reset_index(drop=True)
    cand_df_out = feat_df_out[feat_df_out["quality_grade"] == "D"].copy().reset_index(drop=True)
    assert len(primary_df_out) + len(cand_df_out) == len(feat_df_out)
    assert set(primary_df_out["library_role"].unique()).issubset({"PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED"})
    assert set(cand_df_out["library_role"].unique()).issubset({"CANDIDATE_MS1_POOL"})

    print(f"Final counts: compounds={len(comp_df_out)}, features={len(feat_df_out)} (Primary={len(primary_df_out)}, Cand={len(cand_df_out)}), spectra={len(spec_df_out)}, quar={len(quar_df_out)}, fce={len(fce_df_out)}", flush=True)
    print(f"Quality grades (features):  {feat_df_out['quality_grade'].value_counts().sort_index().to_dict()}", flush=True)
    print(f"Quality grades (compounds): {comp_df_out['quality_grade'].value_counts().sort_index().to_dict()}", flush=True)
    print(f"Actions (compounds):        {comp_df_out['recommended_action'].value_counts().to_dict()}", flush=True)
    print(f"Containers (features):      {feat_df_out['containers_list'].value_counts().head(12).to_dict()}", flush=True)

    # ------------------------------------------------------------------
    # STAGE 5: Export 7 Tables (Parquet + CSV + SQLite) & MSP/MGF
    # ------------------------------------------------------------------
    tables = [
        ("compounds", comp_df_out),
        ("features", feat_df_out),
        ("primary_ms2_features", primary_df_out),
        ("ms1_candidate_pool", cand_df_out),
        ("spectra", spec_df_out),
        ("quarantine_artifacts", quar_df_out),
        ("feature_container_evidence", fce_df_out),
    ]
    for name, df in tables:
        df.to_parquet(TABLES_DIR / f"{name}.parquet", index=False)
        df.to_csv(TABLES_DIR / f"{name}.csv", index=False)

    if SQLITE_PATH.exists():
        SQLITE_PATH.unlink()
    conn = sqlite3.connect(str(SQLITE_PATH))
    conn.execute("PRAGMA foreign_keys = ON;")
    conn.executescript(
        """
        CREATE TABLE compounds (
            compound_id TEXT PRIMARY KEY,
            paper_ids TEXT,
            in_original_paper INTEGER NOT NULL,
            paper_containers TEXT,
            containers_list TEXT NOT NULL,
            n_containers INTEGER NOT NULL,
            is_cross_container INTEGER NOT NULL,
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
            endogenous_analogue_status TEXT NOT NULL,
            recommended_action TEXT NOT NULL,
            homologue_series_id TEXT,
            homologue_step_name TEXT,
            quality_grade TEXT NOT NULL,
            library_role TEXT NOT NULL
        );
        CREATE TABLE features (
            feature_id TEXT PRIMARY KEY,
            legacy_v013_feature_id TEXT,
            compound_id TEXT NOT NULL REFERENCES compounds(compound_id),
            polarity TEXT NOT NULL,
            source_origin TEXT,
            paper_id TEXT,
            in_original_paper INTEGER NOT NULL,
            paper_containers TEXT,
            containers_list TEXT NOT NULL,
            n_containers INTEGER NOT NULL,
            is_cross_container INTEGER NOT NULL,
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
            endogenous_analogue_status TEXT NOT NULL,
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            quality_grade TEXT NOT NULL,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
        );
        CREATE TABLE primary_ms2_features (
            feature_id TEXT PRIMARY KEY REFERENCES features(feature_id),
            legacy_v013_feature_id TEXT,
            compound_id TEXT NOT NULL REFERENCES compounds(compound_id),
            polarity TEXT NOT NULL,
            source_origin TEXT,
            paper_id TEXT,
            in_original_paper INTEGER NOT NULL,
            paper_containers TEXT,
            containers_list TEXT NOT NULL,
            n_containers INTEGER NOT NULL,
            is_cross_container INTEGER NOT NULL,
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
            endogenous_analogue_status TEXT NOT NULL,
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            quality_grade TEXT NOT NULL,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
        );
        CREATE TABLE ms1_candidate_pool (
            feature_id TEXT PRIMARY KEY REFERENCES features(feature_id),
            legacy_v013_feature_id TEXT,
            compound_id TEXT NOT NULL REFERENCES compounds(compound_id),
            polarity TEXT NOT NULL,
            source_origin TEXT,
            paper_id TEXT,
            in_original_paper INTEGER NOT NULL,
            paper_containers TEXT,
            containers_list TEXT NOT NULL,
            n_containers INTEGER NOT NULL,
            is_cross_container INTEGER NOT NULL,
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
            endogenous_analogue_status TEXT NOT NULL,
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            quality_grade TEXT NOT NULL,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
        );
        CREATE TABLE spectra (
            spectrum_id TEXT PRIMARY KEY,
            feature_id TEXT NOT NULL REFERENCES features(feature_id),
            polarity TEXT NOT NULL,
            containers_list TEXT NOT NULL,
            instrument TEXT NOT NULL,
            analyzer_type TEXT NOT NULL,
            acq_mode TEXT NOT NULL,
            collision_energy TEXT NOT NULL,
            precursor_mz REAL NOT NULL,
            obs_prec_mz REAL NOT NULL,
            prec_offset_ppm REAL,
            obs_rt_min REAL,
            dionex_rt_min REAL,
            rt_extrapolated_gt25m INTEGER,
            quality_tier TEXT NOT NULL,
            spec_quality TEXT NOT NULL,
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
        CREATE TABLE feature_container_evidence (
            feature_id TEXT NOT NULL REFERENCES features(feature_id),
            container TEXT NOT NULL,
            in_container_paper INTEGER NOT NULL,
            container_paper_id TEXT,
            n_platforms_in_container INTEGER,
            platforms_in_container TEXT,
            blank_fc REAL,
            n_replicates INTEGER,
            blank_coverage TEXT,
            has_ms2 INTEGER NOT NULL,
            best_ms2_grade_in_container TEXT NOT NULL,
            PRIMARY KEY (feature_id, container)
        );
        CREATE TABLE library_metadata (
            key TEXT PRIMARY KEY,
            value TEXT
        );
        CREATE INDEX idx_features_mz_rt ON features(polarity, canonical_mz, canonical_rt_dionex_min);
        CREATE INDEX idx_features_grade_act ON features(quality_grade, library_role, recommended_action);
        CREATE INDEX idx_spectra_feat ON spectra(feature_id, quality_tier);
        CREATE INDEX idx_fce_container ON feature_container_evidence(container, has_ms2);
        """
    )
    for name, df in tables:
        df.to_sql(name, conn, if_exists="append", index=False)

    meta_kv = [
        ("version", VERSION),
        ("baseline_version", "v0.1.3"),
        ("build_mode", "end_to_end_reproducible_4container"),
        ("containers", "Eppendorf;Fisher;Axygen;Corning"),
        ("scope_framing", "4-container reference DB: Eppendorf (4-plat Bruker-seeded Pos+Neg), Fisher & Axygen (2-plat QEHF+Exploris Pos-only AcquireX/Top8 DDA), Corning Glass (2023 Bruker CSV Pos+Neg Grade C only)"),
        ("build_timestamp_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
        ("n_compounds", str(len(comp_df_out))),
        ("n_features", str(len(feat_df_out))),
        ("n_primary_ms2_features", str(len(primary_df_out))),
        ("n_ms1_candidate_pool", str(len(cand_df_out))),
        ("n_spectra", str(len(spec_df_out))),
        ("n_quarantine", str(len(quar_df_out))),
        ("n_feature_container_evidence", str(len(fce_df_out))),
        ("schema_3dim", "in_original_paper + quality_grade(A/B/C/D) + endogenous_analogue_status/recommended_action(4-tier)"),
    ]
    conn.executemany("INSERT INTO library_metadata(key, value) VALUES (?, ?)", meta_kv)
    conn.commit()
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    conn.close()
    assert len(fk_err) == 0, f"SQLite FK violations: {fk_err[:5]}"
    print("SQLite written & PRAGMA foreign_key_check = 0 violations!", flush=True)

    # Export MSP & MGF
    feat_map = feat_df_out.set_index("feature_id").to_dict("index")
    comp_map = comp_df_out.set_index("compound_id").to_dict("index")
    lib_counts = {}
    for pol, pol_full in [("Pos", "Positive"), ("Neg", "Negative")]:
        pspec = spec_df_out[spec_df_out["polarity"] == pol]
        core = pspec[(pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"].astype(bool))]
        ext = pspec[pspec["quality_tier"].isin(EXTENDED_TIERS)]

        n_core = write_standard_msp_and_mgf_v020(
            core, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.mgf",
            pol_full,
        )
        n_ext = write_standard_msp_and_mgf_v020(
            ext, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.mgf",
            pol_full,
        )
        lib_counts[f"{pol}_Core_AHigh"] = n_core
        lib_counts[f"{pol}_Extended"] = n_ext
        print(f"  Exported {pol}: Core_AHigh={n_core} (MSP+MGF), Extended={n_ext} (MSP+MGF)", flush=True)

    # Export updated Quarantine MSP (version-tagged v0.2.0)
    qmsp_v020 = qmsp_v013_txt.replace("VERSION=v0.1.3", f"VERSION={VERSION}")
    (LIBS_DIR / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp").write_text(qmsp_v020, encoding="utf-8")
    lib_counts["Quarantine_RingingArtifacts_MSP"] = qmsp_v020.count("NAME:")

    # Write detailed build_summary_v0.2.0.json (including EVERY lipid prescreen & carryover disposition!)
    core_mask = (spec_df_out["quality_tier"] == "A_High") & (~spec_df_out["ms2_conflict_flag"].astype(bool))
    per_container_breakdown = {}
    for cname in CONTAINER_ORDER:
        sub_f = feat_df_out[feat_df_out["containers_list"].str.contains(cname, na=False)]
        per_container_breakdown[cname] = {
            "features_total": int(len(sub_f)),
            "primary_ms2": int(sub_f["quality_grade"].isin(["A", "B", "C"]).sum()),
            "grades": sub_f["quality_grade"].value_counts().sort_index().to_dict(),
            "actions": sub_f["recommended_action"].value_counts().to_dict(),
            "unique_to_container": int((sub_f["containers_list"] == cname).sum()),
            "cross_container": int(sub_f["is_cross_container"].sum()),
        }

    summary = {
        "version": VERSION,
        "baseline_version": "v0.1.3",
        "build_mode": "end_to_end_reproducible_4container",
        "counts": {
            "compounds": int(len(comp_df_out)),
            "features": int(len(feat_df_out)),
            "features_pos": int((feat_df_out["polarity"] == "Pos").sum()),
            "features_neg": int((feat_df_out["polarity"] == "Neg").sum()),
            "primary_ms2_features": int(len(primary_df_out)),
            "primary_ms2_pos": int((primary_df_out["polarity"] == "Pos").sum()),
            "primary_ms2_neg": int((primary_df_out["polarity"] == "Neg").sum()),
            "ms1_candidate_pool": int(len(cand_df_out)),
            "spectra": int(len(spec_df_out)),
            "quarantine_artifacts": int(len(quar_df_out)),
            "feature_container_evidence": int(len(fce_df_out)),
        },
        "quality_grades_features": feat_df_out["quality_grade"].value_counts().sort_index().to_dict(),
        "quality_grades_compounds": comp_df_out["quality_grade"].value_counts().sort_index().to_dict(),
        "library_roles_features": feat_df_out["library_role"].value_counts().to_dict(),
        "library_roles_compounds": comp_df_out["library_role"].value_counts().to_dict(),
        "actions_compounds": comp_df_out["recommended_action"].value_counts().to_dict(),
        "actions_features": feat_df_out["recommended_action"].value_counts().to_dict(),
        "actions_spectra": spec_df_out["recommended_action"].value_counts().to_dict(),
        "per_container_breakdown": per_container_breakdown,
        "cross_container_features": int(feat_df_out["is_cross_container"].sum()),
        "cross_container_primary_ms2": int(primary_df_out["is_cross_container"].sum()),
        "spectra_tiers": spec_df_out["quality_tier"].value_counts().to_dict(),
        "spectra_by_instrument_core": (
            spec_df_out[core_mask].groupby(["polarity", "instrument", "acq_mode", "collision_energy"]).size().reset_index(name="n").to_dict("records")
        ),
        "quarantine_by_type": quar_df_out["artifact_type"].value_counts().to_dict(),
        "merge_stats": {
            "corning_merged": n_corn_merged,
            "corning_added": n_corn_added,
            "corning_quarantined": n_corn_quar,
            "fisher_axygen_ms2_merged": n_mc_merged,
            "fisher_axygen_ms2_added": n_mc_new,
            "ms2_merge_guard_blocked_mc": ms2_merge_blocked_mc,
            "splash_blocked_mc": splash_blocked_mc,
            "ms1_attached_existing": n_ms1_attached_existing,
            "ms1_added_cross_container_D": n_ms1_added_xc,
            "ms1_added_strict10x_D": n_ms1_added_10x,
        },
        "lipid_prescreen_summary": {
            "total_hits": len(lipid_prescreen_log),
            "promoted_warn": sum(1 for x in lipid_prescreen_log if x["disposition"] == "PROMOTE_WARN_ENDOGENOUS"),
            "excluded_carryover": len(excluded_carryover_log),
            "false_positive_synthetic": sum(1 for x in lipid_prescreen_log if x["disposition"] == "FALSE_POSITIVE_SYNTHETIC"),
        },
        "lipid_prescreen_dispositions": lipid_prescreen_log,
        "library_exports": lib_counts,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(REF_DB_ROOT / f"build_summary_{VERSION}.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\nLipidCAT {VERSION} build finished cleanly in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
