#!/usr/bin/env python3
"""
Build Lipid CAT Multi-Container Reference Database v0.3.0.

Deterministically builds v0.3.0 atop the frozen v0.2.0 (Git 908ccff) empirical baseline,
integrating:
  1. Pre-Stage QC & Hygiene Fixes (prestage_cleanup_manifest.json):
     - Split LCAT_MC_POS_0010 into LCAT_MC_POS_0010 (3.591m / Corning G0018 3.470m) +
       LCAT_MC_POS_0010_S2 (3.086m phenolic C18H24O2 isomer)
     - Demote the 4 other same-instrument/container >0.40m A_High spectra to B4_OffRT
     - Sync prescreen metadata drift (LCAT_E_POS_0491, LCAT_MC_POS_1298)
     - Demote tightened 59.0604-BP + sub-15% FMD/212-Da (9 specs) & BP_is_FMD (8 specs incl. LCAT_E_SPEC_01921)
  2. Policy A3: Conservative Fisher/Axygen co-elution adduct grouping (v030_adduct_groups.csv),
     preserving 100% of v0.2.0 feature_ids and 100% of v0.1.3 LCAT_E_CMP_* compound IDs.
  3. Policy A4: Continuous-eluter tagging (elution_profile: continuous_bleed vs chromatographic_peak)
     with unified chemical annotation propagation across all RT slices.
  4. 4-Tier Hierarchical Chemical Annotation (Schymanski Level 1..5):
     - Tier 1: Authentic Contaminant Standards (level1_v020_matches.csv + 414-spectrum supplementary
       level1_authentic_standards table & LipidCAT_v0.3.0_Level1_Authentic_Standards.{msp,mgf})
     - D1 Negative Disproofs: Downgrade Paper P0072 (PPG(12)) to Unannotated_Paper_Discrepancy and
       flag P0071 (PPG(6)) cleanly while preserving paper_id traceability.
     - Tier 2: Chemist-vetted Level 2a & endogenous lipid triage (tier2_l2a_and_lipid_triage.csv)
       — ZERO NIST spectra redistributed in ref_db/ (read-only annotation provenance ONLY!).
     - Tier 3/4: Subagent Manual Elucidation (continuous_eluters_elucidated.csv,
       hubs_01_25_elucidated.csv, hubs_26_50_elucidated.csv) + SIRIUS 6.6.4 (CANOPUS + CSI:FingerID) +
       msbuddy 2.1.2 + Custom Si/PDMS & Polymer KMD engine + NORMAN SLE / LMSD safety guard.
  5. STRICT USER POLICY A2:
     - ONLY Level_1 and chemist-verified Level_2a exogenous features may be promoted to
       EXCLUDE_CONFIRMED_EXOGENOUS. ALL Level_2b/3/4/5 synthetic leachables remain
       EXCLUDE_UNANNOTATED_LEACHABLE (while carrying full honest structural/class/formula metadata).
     - All verified endogenous lipid mimics are promoted to WARN_QUANT_INTERFERENCE.

Protected directories (NEVER modified):
  raw_data/, literature/, target_lists/, processed_data/others/, admin/map_filename_renames.tsv
Files owned by data-audit (NEVER modified here):
  ref_db/audit/, ref_db/README.md, ref_db/CHANGELOG.md, pipeline/README.md, admin/
"""

import argparse
import hashlib
import json
import math
import re
import shutil
import sqlite3
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

# ==============================================================================
# PATHS & CONSTANTS
# ==============================================================================
REPO_ROOT = Path(__file__).resolve().parents[2]
REF_DB_ROOT = REPO_ROOT / "ref_db"
TABLES_DIR = REF_DB_ROOT / "tables"
LIBS_DIR = REF_DB_ROOT / "libraries"

VERSION = "v0.3.0"
BASELINE_VERSION = "v0.2.0"
BASELINE_COMMIT = "908ccff"
SQLITE_PATH = REF_DB_ROOT / f"lipid_cat_{VERSION}.sqlite"

ANNO_DIR = REPO_ROOT / "processed_data" / "exploration" / "05_v030_annotation"
V020_CACHE_DIR = ANNO_DIR / "v020_frozen_snapshot"
L1_DIR = ANNO_DIR / "level1_standards"
T2_DIR = ANNO_DIR / "tier2_level2a"
T3_DIR = ANNO_DIR / "tier3_and_sirius"
SIRIUS_DIR = ANNO_DIR / "sirius"
MANUAL_DIR = ANNO_DIR / "manual_elucidation"

CONTAINER_ORDER = ["Eppendorf", "Fisher", "Axygen", "Corning"]
GRADE_RANK = {"A": 4, "B": 3, "C": 2, "D": 1}
ROLE_RANK = {"PRIMARY_MS2_CORE": 3, "PRIMARY_MS2_EXTENDED": 2, "CANDIDATE_MS1_POOL": 1}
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
TIER_TO_SPEC_QUALITY = {
    "A_High": "High",
    "B1_Chimeric": "Chimeric",
    "B2_LowFrag": "LowFrag",
    "B3_UnverifiedPurity_2023CSV": "UnverifiedPurity_2023CSV",
    "B4_OffRT": "OffRT",
    "B5_SinglePlat_Gt1000Da": "SinglePlat_Gt1000Da",
    "C_LowSignal": "LowSignal",
}
TIER_RANK = {
    "A_High": 6,
    "B5_SinglePlat_Gt1000Da": 5,
    "B4_OffRT": 4,
    "B1_Chimeric": 3,
    "B2_LowFrag": 2,
    "B3_UnverifiedPurity_2023CSV": 1,
    "C_LowSignal": 0,
}
EXTENDED_TIERS = {
    "A_High",
    "B1_Chimeric",
    "B2_LowFrag",
    "B3_UnverifiedPurity_2023CSV",
    "B4_OffRT",
    "B5_SinglePlat_Gt1000Da",
}
SCHYMANSKI_RANK = {
    "Level_1": 7,
    "Level_2a": 6,
    "Level_2b": 5,
    "Level_3": 4,
    "Level_4": 3,
    "Unannotated_Paper_Discrepancy": 2,
    "Level_5": 1,
}
VALID_SCHYMANSKI = set(SCHYMANSKI_RANK.keys())
FORMULA_RE = re.compile(r"^([A-Z][a-z]?\d*)+[+-]?$")
BAD_STRS = {"", "nan", "none", "null", "na", "n/a"}

ATOM_MASS = {
    "H": 1.00782503223, "B": 11.00930536, "C": 12.0, "N": 14.00307400443, "O": 15.99491461957,
    "F": 18.99840316273, "Na": 22.9897692820, "Mg": 23.9850417, "Si": 27.97692653465,
    "P": 30.97376199842, "S": 31.9720711744, "Cl": 34.968852682,
    "K": 38.9637064864, "Ca": 39.96259086, "Br": 78.9183376, "I": 126.9044719, "D": 2.01410177812,
    "e": 0.000548579909,
}

# Ordered by chemical preference (monomer standard adducts first, then ISFs, solvent/TEA, multimers, z=2, M+2)
POS_ADDUCT_SPECS = [
    ("[M+H]+", 1, ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[M+NH4]+", 1, ATOM_MASS["N"] + 4 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[M+Na]+", 1, ATOM_MASS["Na"] - ATOM_MASS["e"], 1),
    ("[M+K]+", 1, ATOM_MASS["K"] - ATOM_MASS["e"], 1),
    ("[M-H2O+H]+", 1, -ATOM_MASS["O"] - ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[M-2H2O+H]+", 1, -2 * ATOM_MASS["O"] - 3 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[M-H2O+NH4]+", 1, ATOM_MASS["N"] + 2 * ATOM_MASS["H"] - ATOM_MASS["O"] - ATOM_MASS["e"], 1),
    ("[M-NH3+H]+", 1, -ATOM_MASS["N"] - 2 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[M-NH3-H2O+H]+", 1, -ATOM_MASS["N"] - ATOM_MASS["O"] - 4 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[M+2Na-H]+", 1, 2 * ATOM_MASS["Na"] - ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[M+ACN+H]+", 1, 2 * ATOM_MASS["C"] + 4 * ATOM_MASS["H"] + ATOM_MASS["N"] - ATOM_MASS["e"], 1),
    ("[M+ACN+NH4]+", 1, 2 * ATOM_MASS["C"] + 7 * ATOM_MASS["H"] + 2 * ATOM_MASS["N"] - ATOM_MASS["e"], 1),
    ("[M+ACN+Na]+", 1, 2 * ATOM_MASS["C"] + 3 * ATOM_MASS["H"] + ATOM_MASS["N"] + ATOM_MASS["Na"] - ATOM_MASS["e"], 1),
    ("[M+CH3OH+H]+", 1, ATOM_MASS["C"] + 5 * ATOM_MASS["H"] + ATOM_MASS["O"] - ATOM_MASS["e"], 1),
    ("[M+TEA+H]+", 1, 6 * ATOM_MASS["C"] + 16 * ATOM_MASS["H"] + ATOM_MASS["N"] - ATOM_MASS["e"], 1),
    ("[M-C4H8+H]+", 1, -4 * ATOM_MASS["C"] - 7 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[M-C4H9O+H]+", 1, -4 * ATOM_MASS["C"] - 8 * ATOM_MASS["H"] - ATOM_MASS["O"] - ATOM_MASS["e"], 1),
    ("[M-C4H10O+H]+", 1, -4 * ATOM_MASS["C"] - 9 * ATOM_MASS["H"] - ATOM_MASS["O"] - ATOM_MASS["e"], 1),
    ("[2M+H]+", 2, ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[2M+NH4]+", 2, ATOM_MASS["N"] + 4 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[2M-NH3+H]+", 2, -ATOM_MASS["N"] - 2 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[2M+Na]+", 2, ATOM_MASS["Na"] - ATOM_MASS["e"], 1),
    ("[2M+K]+", 2, ATOM_MASS["K"] - ATOM_MASS["e"], 1),
    ("[2M+ACN+NH4]+", 2, 2 * ATOM_MASS["C"] + 7 * ATOM_MASS["H"] + 2 * ATOM_MASS["N"] - ATOM_MASS["e"], 1),
    ("[2M+H+ACN+NH4]2+", 2, 2 * ATOM_MASS["C"] + 8 * ATOM_MASS["H"] + 2 * ATOM_MASS["N"] - 2 * ATOM_MASS["e"], 2),
    ("[M+2H]2+", 1, 2 * ATOM_MASS["H"] - 2 * ATOM_MASS["e"], 2),
    ("[M+H+NH4]2+", 1, ATOM_MASS["N"] + 5 * ATOM_MASS["H"] - 2 * ATOM_MASS["e"], 2),
    ("[M+2NH4]2+", 1, 2 * ATOM_MASS["N"] + 8 * ATOM_MASS["H"] - 2 * ATOM_MASS["e"], 2),
    ("[M+H+Na]2+", 1, ATOM_MASS["H"] + ATOM_MASS["Na"] - 2 * ATOM_MASS["e"], 2),
    ("[M+NH4+Na]2+", 1, ATOM_MASS["N"] + 4 * ATOM_MASS["H"] + ATOM_MASS["Na"] - 2 * ATOM_MASS["e"], 2),
    ("[M+2Na]2+", 1, 2 * ATOM_MASS["Na"] - 2 * ATOM_MASS["e"], 2),
    ("[M+2+NH4]+", 1, ATOM_MASS["N"] + 4 * ATOM_MASS["H"] + 1.9968 - ATOM_MASS["e"], 1),
    ("[3M+H]+", 3, ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    ("[3M+Na]+", 3, ATOM_MASS["Na"] - ATOM_MASS["e"], 1),
    ("[4M+Na]+", 4, ATOM_MASS["Na"] - ATOM_MASS["e"], 1),
    ("[M]+", 1, 0.0, 1),
]
NEG_ADDUCT_SPECS = [
    ("[M-H]-", 1, -ATOM_MASS["H"] + ATOM_MASS["e"], 1),
    ("[M+FA-H]-", 1, ATOM_MASS["C"] + ATOM_MASS["H"] + 2 * ATOM_MASS["O"] + ATOM_MASS["e"], 1),
    ("[M+Cl]-", 1, ATOM_MASS["Cl"] + ATOM_MASS["e"], 1),
    ("[M-H2O-H]-", 1, -ATOM_MASS["O"] - 3 * ATOM_MASS["H"] + ATOM_MASS["e"], 1),
    ("[M+Hac-H]-", 1, 2 * ATOM_MASS["C"] + 3 * ATOM_MASS["H"] + 2 * ATOM_MASS["O"] + ATOM_MASS["e"], 1),
    ("[M+Na-2H]-", 1, ATOM_MASS["Na"] - 2 * ATOM_MASS["H"] + ATOM_MASS["e"], 1),
    ("[M+NaHCOO-H]-", 1, ATOM_MASS["Na"] + ATOM_MASS["C"] + 2 * ATOM_MASS["O"] + ATOM_MASS["e"], 1),
    ("[2M-H]-", 2, -ATOM_MASS["H"] + ATOM_MASS["e"], 1),
    ("[2M+FA-H]-", 2, ATOM_MASS["C"] + ATOM_MASS["H"] + 2 * ATOM_MASS["O"] + ATOM_MASS["e"], 1),
    ("[2M+Na-2H]-", 2, ATOM_MASS["Na"] - 2 * ATOM_MASS["H"] + ATOM_MASS["e"], 1),
    ("[M-2H]2-", 1, -2 * ATOM_MASS["H"] + 2 * ATOM_MASS["e"], 2),
    ("[M]-", 1, 0.0, 1),
]
ADDUCT_SPEC_MAP = {nm: (mult, delta, z) for nm, mult, delta, z in (POS_ADDUCT_SPECS + NEG_ADDUCT_SPECS)}
ADDUCT_SPEC_MAP["[M-H+HCOOH]-"] = ADDUCT_SPEC_MAP["[M+FA-H]-"]
ADDUCT_SPEC_MAP["[M+HCOO]-"] = ADDUCT_SPEC_MAP["[M+FA-H]-"]
ADDUCT_SPEC_MAP["[2M-H+HCOOH]-"] = ADDUCT_SPEC_MAP["[2M+FA-H]-"]


def calc_formula_exact_mass(f):
    s = clean_str(f)
    if not s:
        return np.nan
    chg = 1 if s.endswith("+") else (-1 if s.endswith("-") else 0)
    if chg:
        s = s[:-1]
    toks = re.findall(r"([A-Z][a-z]?)(\d*)", s)
    if not toks or "".join(a + b for a, b in toks) != s:
        return np.nan
    m = 0.0
    for el, cnt in toks:
        if el not in ATOM_MASS:
            return np.nan
        m += ATOM_MASS[el] * (int(cnt) if cnt else 1)
    return m - chg * ATOM_MASS["e"]


def calc_adduct_theo_mz(neutral_mass, adduct):
    add = clean_str(adduct)
    if add in ADDUCT_SPEC_MAP:
        mult, delta, z = ADDUCT_SPEC_MAP[add]
        return (mult * neutral_mass + delta) / z, z
    m = re.match(r"^\[(\d*)M(?:\+(\d*)Na(?!HCOO))?(?:\+(\d*)NaHCOO)?-(\d*)H\]-$", add)
    if m:
        k = int(m.group(1)) if m.group(1) else 1
        b_na = (int(m.group(2)) if m.group(2) else 1) if re.search(r"\+\d*Na(?!HCOO)", add) else 0
        c_naf = (int(m.group(3)) if m.group(3) else 1) if "NaHCOO" in add else 0
        d_h = int(m.group(4)) if m.group(4) else 1
        m_nahcoo = ATOM_MASS["Na"] + ATOM_MASS["H"] + ATOM_MASS["C"] + 2 * ATOM_MASS["O"]
        return k * neutral_mass + b_na * ATOM_MASS["Na"] + c_naf * m_nahcoo - d_h * ATOM_MASS["H"] + ATOM_MASS["e"], 1
    m2 = re.match(r"^\[Na(\d+)\(HCOO\)(\d+)\]([+-])$", add)
    if m2:
        n_na, n_f, sgn = int(m2.group(1)), int(m2.group(2)), m2.group(3)
        m_f = ATOM_MASS["H"] + ATOM_MASS["C"] + 2 * ATOM_MASS["O"]
        return n_na * ATOM_MASS["Na"] + n_f * m_f + (ATOM_MASS["e"] if sgn == "-" else -ATOM_MASS["e"]), 1
    return np.nan, 1


def resolve_best_adduct(neutral_mass, obs_mz, polarity, cur_adduct="", tol_ppm=10.0):
    # First check inorganic sodium-formate cluster [Na_a(HCOO)_b]+/-
    if polarity == "Pos" and abs(obs_mz - 430.9138) <= 0.005:
        t_mz, _ = calc_adduct_theo_mz(neutral_mass, "[Na7(HCOO)6]+")
        if abs(obs_mz - t_mz) / t_mz * 1e6 <= tol_ppm:
            return "[Na7(HCOO)6]+", 1, abs(obs_mz - t_mz) / t_mz * 1e6
    # If current adduct is valid & already <= tol_ppm (and not generic), keep it
    cur = clean_str(cur_adduct)
    if cur and "?" not in cur:
        t_mz, z_cur = calc_adduct_theo_mz(neutral_mass, cur)
        if not np.isnan(t_mz):
            err = abs(obs_mz - t_mz) / t_mz * 1e6
            if err <= tol_ppm:
                return cur, z_cur, err
    specs = POS_ADDUCT_SPECS if polarity == "Pos" else NEG_ADDUCT_SPECS
    matches = []
    for idx_pref, (nm, mult, delta, z) in enumerate(specs):
        theo = (mult * neutral_mass + delta) / z
        if theo <= 0:
            continue
        err = abs(obs_mz - theo) / theo * 1e6
        if err <= tol_ppm:
            # Prefer exact monomer/standard adducts (low idx_pref) when both are well within tolerance, else lowest ppm
            matches.append((0 if idx_pref < 10 else 1, round(err, 1) > 4.0, idx_pref, err, nm, z))
    if not matches:
        return None
    matches.sort()
    _, _, _, err, nm, z = matches[0]
    return nm, z, err


def clean_str(v):
    if v is None:
        return ""
    if isinstance(v, float) and math.isnan(v):
        return ""
    s = str(v).strip()
    return "" if s.lower() in BAD_STRS else s


def sort_containers(items):
    uniq = {clean_str(x) for x in items if clean_str(x)}
    ordered = [c for c in CONTAINER_ORDER if c in uniq] + sorted(uniq - set(CONTAINER_ORDER))
    return ";".join(ordered)


def validate_rdkit_structure(formula, smiles, inchikey):
    """Validate & canonicalize SMILES/InChIKey/Formula via RDKit; return clean (formula, smiles, inchikey)."""
    f_clean = clean_str(formula)
    s_clean = clean_str(smiles)
    ik_clean = clean_str(inchikey)

    if s_clean:
        mol = Chem.MolFromSmiles(s_clean)
        if mol is None:
            # Try largest organic fragment if salt notation slipped in
            if "." in s_clean:
                mol = Chem.MolFromSmiles(max(s_clean.split("."), key=len))
        if mol is not None:
            s_clean = Chem.MolToSmiles(mol, canonical=True)
            try:
                ik_clean = Chem.MolToInchiKey(mol)
            except Exception:
                pass
            rd_form = rdMolDescriptors.CalcMolFormula(mol)
            if not f_clean or (f_clean != rd_form and f_clean != rd_form.replace("+", "").replace("-", "")):
                f_clean = rd_form.replace("+", "").replace("-", "")
        else:
            s_clean = ""
            ik_clean = ""

    if f_clean and not FORMULA_RE.match(f_clean):
        f_clean = ""
    return f_clean, s_clean, ik_clean


def ensure_v020_frozen_snapshot():
    """
    Ensure immutable v0.2.0 (908ccff) SQLite + Quarantine MSP exist in gitignored cache
    so build_v0_3_0.py remains 100% reproducible even after obsolete v0.2.0 files are removed from ref_db/.
    """
    V020_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    snap_sql = V020_CACHE_DIR / "lipid_cat_v0.2.0.sqlite"
    snap_qmsp = V020_CACHE_DIR / "LipidCAT_v0.2.0_Quarantine_RingingArtifacts.msp"

    src_sql = REF_DB_ROOT / "lipid_cat_v0.2.0.sqlite"
    src_qmsp = LIBS_DIR / "LipidCAT_v0.2.0_Quarantine_RingingArtifacts.msp"

    if not snap_sql.exists():
        if src_sql.exists():
            shutil.copy2(src_sql, snap_sql)
            print(f"Cached frozen v0.2.0 SQLite snapshot -> {snap_sql}", flush=True)
        else:
            # Re-extract bit-exact binary from frozen git commit 908ccff
            print(f"Restoring frozen v0.2.0 SQLite from git {BASELINE_COMMIT}...", flush=True)
            with open(snap_sql, "wb") as fh:
                subprocess.run(
                    ["git", "show", f"{BASELINE_COMMIT}:ref_db/lipid_cat_v0.2.0.sqlite"],
                    cwd=str(REPO_ROOT), stdout=fh, check=True,
                )
    if not snap_qmsp.exists():
        if src_qmsp.exists():
            shutil.copy2(src_qmsp, snap_qmsp)
        else:
            with open(snap_qmsp, "wb") as fh:
                subprocess.run(
                    ["git", "show", f"{BASELINE_COMMIT}:ref_db/libraries/LipidCAT_v0.2.0_Quarantine_RingingArtifacts.msp"],
                    cwd=str(REPO_ROOT), stdout=fh, check=True,
                )
    return snap_sql, snap_qmsp


def load_v020_baseline(snap_sql: Path):
    conn = sqlite3.connect(f"file:{snap_sql}?mode=ro", uri=True)
    comp_df = pd.read_sql_query("SELECT * FROM compounds", conn)
    feat_df = pd.read_sql_query("SELECT * FROM features", conn)
    spec_df = pd.read_sql_query("SELECT * FROM spectra", conn)
    quar_df = pd.read_sql_query("SELECT * FROM quarantine_artifacts", conn)
    fce_df = pd.read_sql_query("SELECT * FROM feature_container_evidence", conn)
    conn.close()
    return comp_df, feat_df, spec_df, quar_df, fce_df


# ==============================================================================
# MSP & MGF EXPORTERS (v0.3.0 FULL 4-DIM + SCHYMANSKI + ELUTION PROFILE + L1 STD)
# ==============================================================================
def write_standard_msp_and_mgf_v030(spec_df, feat_map, comp_map, msp_path, mgf_path, polarity):
    n_written = 0
    with open(msp_path, "w", encoding="utf-8", newline="\n") as fmsp, open(mgf_path, "w", encoding="utf-8", newline="\n") as fmgf:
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
            off_ppm = float(s["prec_offset_ppm"]) if pd.notna(s["prec_offset_ppm"]) else 0.0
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
            schy = clean_str(f.get("schymanski_level", "")) or clean_str(c.get("schymanski_level", "")) or "Level_5"
            ann_src = clean_str(f.get("annotation_source", "")) or clean_str(c.get("annotation_source", ""))
            canopus = clean_str(f.get("sirius_canopus_class", "")) or clean_str(c.get("sirius_canopus_class", ""))
            elut = clean_str(f.get("elution_profile", "")) or "chromatographic_peak"

            meta_kv = [
                ("LCAT_SPEC", s["spectrum_id"]),
                ("LCAT_FEAT", fid),
                ("LCAT_CMP", cid),
                ("VERSION", VERSION),
                ("LIBRARY_ROLE", role),
                ("QUALITY_GRADE", qgrade),
                ("SPEC_QUALITY", squal),
                ("QUALITY", tier),
                ("SCHYMANSKI_LEVEL", schy),
                ("ELUTION_PROFILE", elut),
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
            if ann_src:
                meta_kv.append(("ANNOTATION_SOURCE", ann_src))
            if canopus:
                meta_kv.append(("SIRIUS_CANOPUS_CLASS", canopus))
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

            # Escape ';' and newlines inside values so MSP COMMENT ';' key=val delimiter stays 100% clean!
            meta_kv = [(k, re.sub(r"[\r\n]+", " ", str(v)).replace(";", ",").replace("=", ":")) for k, v in meta_kv]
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

            # ---- MGF ----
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


def write_level1_standards_msp_and_mgf(l1_df, msp_path, mgf_path):
    """Export 414 supplementary Level 1 authentic contaminant standard spectra (MSP + MGF)."""
    n_written = 0
    with open(msp_path, "w", encoding="utf-8", newline="\n") as fmsp, open(mgf_path, "w", encoding="utf-8", newline="\n") as fmgf:
        for _, r in l1_df.iterrows():
            peaks = json.loads(r["peaks_json"])
            if not peaks:
                continue
            sid = clean_str(r["std_spectrum_id"])
            cname = clean_str(r["chemical_name"])
            cclass = clean_str(r["chemical_class"])
            series_id = clean_str(r["series_id"])
            formula = clean_str(r["formula"])
            smiles = clean_str(r["smiles"])
            inchikey = clean_str(r["inchikey"])
            adduct = clean_str(r["adduct"]) or "[M+H]+"
            pol = "Positive" if clean_str(r["polarity"]) in ("Pos", "Positive") else "Negative"
            ch_sign = "+" if pol == "Positive" else "-"
            charge = int(r["charge"]) if pd.notna(r["charge"]) and int(r["charge"]) > 0 else 1
            theo_mz = float(r["theo_prec_mz"])
            obs_mz = float(r["obs_prec_mz"])
            off_ppm = float(r["prec_offset_ppm"]) if pd.notna(r["prec_offset_ppm"]) else 0.0
            rt_min = round(float(r["dionex_rt_min"]), 3)
            rt_sec = round(rt_min * 60.0, 2)
            obs_rt = round(float(r["obs_rt_min"]), 3) if pd.notna(r["obs_rt_min"]) else rt_min
            inst = clean_str(r["platform"])
            inst_type = clean_str(r["analyzer_type"])
            ce = clean_str(r["collision_energy"])
            acq = clean_str(r["acq_mode"])
            qtier = clean_str(r["quality_tier"])
            iso_tag = clean_str(r["isotope_tag"]) or "M0"
            title_core = re.sub(r"[\r\n]+", " ", f"{sid} | {cname} | {adduct} | {ce}").strip()

            meta_kv = [
                ("LCAT_STD_SPEC", sid),
                ("VERSION", VERSION),
                ("LIBRARY_ROLE", "LEVEL1_AUTHENTIC_STANDARDS_SUPPLEMENTARY"),
                ("SCHYMANSKI_LEVEL", "Level_1"),
                ("SERIES_ID", series_id),
                ("CHEMICAL_CLASS", cclass),
                ("ISOTOPE_TAG", iso_tag),
                ("QUALITY", qtier),
                ("ACTION", "EXCLUDE_CONFIRMED_EXOGENOUS"),
                ("ENDOGENOUS_STATUS", "CONFIRMED_EXOGENOUS"),
                ("ACQ_MODE", acq),
                ("OBS_PRECURSORMZ", f"{obs_mz:.5f}"),
                ("PREC_OFFSET_PPM", f"{off_ppm:+.2f}"),
                ("OBS_RT", f"{obs_rt:.3f}"),
                ("RT_CAL_SOURCE", clean_str(r["rt_cal_source"])),
                ("SOURCE_FILE", clean_str(r["source_file"])),
            ]
            if pd.notna(r["precursor_purity"]):
                meta_kv.append(("PURITY", f"{float(r['precursor_purity']):.3f}"))
            if pd.notna(r["ms2_snr"]):
                meta_kv.append(("SNR", f"{float(r['ms2_snr']):.1f}"))
            amb = clean_str(r.get("structure_ambiguity_note", ""))
            if amb:
                meta_kv.append(("STRUCTURE_NOTE", amb))

            meta_kv = [(k, re.sub(r"[\r\n]+", " ", str(v)).replace(";", ",").replace("=", ":")) for k, v in meta_kv]
            comment_str = ";".join(f"{k}={v}" for k, v in meta_kv)

            # ---- MSP ----
            fmsp.write(f"NAME: {title_core}\n")
            fmsp.write(f"PRECURSORMZ: {theo_mz:.5f}\n")
            fmsp.write(f"PRECURSORTYPE: {adduct}\n")
            fmsp.write(f"RETENTIONTIME: {rt_min:.3f}\n")
            fmsp.write(f"IONMODE: {pol}\n")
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
            fmgf.write("BEGIN IONS\n")
            fmgf.write(f"TITLE={title_core}\n")
            fmgf.write(f"PEPMASS={theo_mz:.5f}\n")
            fmgf.write(f"CHARGE={charge}{ch_sign}\n")
            fmgf.write(f"RTINSECONDS={rt_sec:.2f}\n")
            fmgf.write(f"IONMODE={pol}\n")
            fmgf.write(f"ADDUCT={adduct}\n")
            fmgf.write(f"SPECTRUMID={sid}\n")
            fmgf.write(f"INSTRUMENTTYPE={inst_type}\n")
            fmgf.write(f"INSTRUMENT={inst}\n")
            fmgf.write(f"COLLISION_ENERGY={ce}\n")
            for k, v in meta_kv:
                if k == "LCAT_STD_SPEC":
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
# HELPER: RECOMPUTE FEATURE/COMPOUND SPECTRUM COUNTS, GRADES & ROLES
# ==============================================================================
def recompute_feature_spectral_stats(feat_records, spec_df):
    specs_by_fid = defaultdict(list)
    for idx, r in spec_df.iterrows():
        specs_by_fid[r["feature_id"]].append((idx, r))

    spec_df["is_primary_representative"] = 0

    for fid, f in feat_records.items():
        slist = specs_by_fid.get(fid, [])
        n_tot = len(slist)
        ahigh = [x for x in slist if x[1]["quality_tier"] == "A_High"]
        core = [x for x in ahigh if not bool(x[1]["ms2_conflict_flag"])]
        ext = [x for x in slist if x[1]["quality_tier"] in EXTENDED_TIERS]

        f["n_spectra_total"] = n_tot
        f["n_spectra_AHigh"] = len(ahigh)
        f["n_spectra_core_AHigh"] = len(core)
        f["n_spectra_extended"] = len(ext)
        f["ms2_conflict_flag"] = 1 if any(bool(x[1]["ms2_conflict_flag"]) for x in slist) else 0

        if not slist:
            f["best_ms2_tier"] = "None"
        else:
            best_t = max((x[1]["quality_tier"] for x in slist), key=lambda t: TIER_RANK.get(t, -1))
            f["best_ms2_tier"] = best_t

        # Re-select clean non-conflict primary representative spectrum (STRICT: never set on ms2_conflict_flag=1!)
        usable = [x for x in ext if not bool(x[1]["ms2_conflict_flag"])]
        if usable:
            rep_idx, _ = sorted(
                usable,
                key=lambda x: (
                    -TIER_RANK.get(x[1]["quality_tier"], -1),
                    0 if "Orbitrap" in clean_str(x[1]["analyzer_type"]) else 1,
                    0 if ("40" in clean_str(x[1]["collision_energy"]) or "35" in clean_str(x[1]["collision_energy"])) else 1,
                    -(int(x[1]["n_non_prec_gt5pct"]) if pd.notna(x[1]["n_non_prec_gt5pct"]) else 0),
                    -(float(x[1]["ms2_snr"]) if pd.notna(x[1]["ms2_snr"]) else 0.0),
                ),
            )[0]
            spec_df.at[rep_idx, "is_primary_representative"] = 1

        # Recompute quality_grade & library_role consistently with v0.2.0 policy (exact backward substatus parity!)
        if len(core) >= 1:
            core_plats = {clean_str(x[1]["instrument"]) for x in core}
            if len(core_plats) >= 2:
                f["quality_grade"] = "A"
                f["library_role"] = "PRIMARY_MS2_CORE"
                f["candidate_substatus"] = "Primary_Core_GradeA_MultiPlat"
            else:
                f["quality_grade"] = "B"
                f["library_role"] = "PRIMARY_MS2_CORE"
                f["candidate_substatus"] = "Primary_Core_GradeB_SinglePlatHigh"
        elif len(ext) >= 1:
            f["quality_grade"] = "C"
            f["library_role"] = "PRIMARY_MS2_EXTENDED"
            f["candidate_substatus"] = "Primary_Extended_GradeC_Caveat"
        else:
            f["quality_grade"] = "D"
            f["library_role"] = "CANDIDATE_MS1_POOL"
            f["candidate_substatus"] = "C_LowSignal_Only" if n_tot > 0 else "MS1_Only"


# ==============================================================================
# MAIN v0.3.0 BUILDER
# ==============================================================================
def main():
    parser = argparse.ArgumentParser(description="Build Lipid CAT Reference Database v0.3.0")
    parser.add_argument("--keep-v020-files", action="store_true", help="Do not delete obsolete v0.2.0 files in ref_db/")
    args = parser.parse_args()

    t0 = time.time()
    print(f"=== Building LipidCAT Multi-Container Reference Database {VERSION} ===", flush=True)

    # ------------------------------------------------------------------
    # STAGE 0: Load Immutable v0.2.0 (908ccff) Baseline
    # ------------------------------------------------------------------
    snap_sql, snap_qmsp = ensure_v020_frozen_snapshot()
    comp_df, feat_df, spec_df, quar_df, fce_df = load_v020_baseline(snap_sql)
    qmsp_v020_txt = snap_qmsp.read_text(encoding="utf-8")
    v020_feat_ids = set(feat_df["feature_id"])
    v020_exog_feat_ids = set(feat_df[feat_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS"]["feature_id"])
    v020_exog_cmp_ids = set(comp_df[comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS"]["compound_id"])
    v013_e_cmp_ids = {c for c in comp_df["compound_id"] if str(c).startswith("LCAT_E_CMP_")}
    print(f"Loaded v0.2.0 baseline: compounds={len(comp_df)}, features={len(feat_df)}, spectra={len(spec_df)}, quar={len(quar_df)}, fce={len(fce_df)}", flush=True)

    comp_records = {r["compound_id"]: dict(r) for _, r in comp_df.iterrows()}
    feat_records = {r["feature_id"]: dict(r) for _, r in feat_df.iterrows()}
    fce_map = {(r["feature_id"], r["container"]): dict(r) for _, r in fce_df.iterrows()}

    # Initialize new v0.3.0 columns on compounds & features
    for c in comp_records.values():
        al = clean_str(c.get("annotation_level", ""))
        sn = clean_str(c.get("structural_name", ""))
        if al == "Unannotated_Paper_Discrepancy" or sn.startswith("Unconfirmed"):
            c["schymanski_level"] = "Unannotated_Paper_Discrepancy"
            c["annotation_source"] = "Paper_SI_Disputed"
            c["annotation_rationale"] = sn
        elif al in ("MS2_confirmed_Paper", "Known_adduct_or_TableS8_of_Paper"):
            c["schymanski_level"] = "Level_2a"
            c["annotation_source"] = "Paper_SI2_RDKit"
            c["annotation_rationale"] = f"Curated from original Lipid CAT paper ({al})"
        elif al == "L2_Inorganic_Cluster_Series_Confirmed":
            c["schymanski_level"] = "Level_2b"
            c["annotation_source"] = "Corning_Inorganic_Cluster_Series"
            c["annotation_rationale"] = "Borosilicate glass sodium-formate inorganic cluster series (v0.2.0)"
        elif al in ("Audit_v0.1.3_MS2_Confirmed", "Audit_v0.2.0_MS2_Confirmed", "Audit_v0.2.0_MS2_DAG_Confirmed"):
            c["schymanski_level"] = "Level_2a"
            c["annotation_source"] = al
            c["annotation_rationale"] = f"Confirmed by MS2 library/diagnostic audit ({al})"
            # Backfill missing neutral formula on legacy v0.2.0 prescreen endogenous mimics
            if not clean_str(c.get("formula", "")):
                sn_l = sn.lower()
                if "erucamide" in sn_l:
                    c["formula"] = "C22H43NO"
                elif "stearamide" in sn_l:
                    c["formula"] = "C18H37NO"
                elif "oleic acid" in sn_l:
                    c["formula"] = "C18H34O2"
                elif "stearic acid" in sn_l:
                    c["formula"] = "C18H36O2"
        elif al == "Solvent_Overlap_SI1":
            c["schymanski_level"] = "Level_5"
            c["annotation_source"] = "Paper_SI1_Solvent_Tables"
            c["annotation_rationale"] = "Solvent background ion (SI1 Tables S1-S3)"
        else:
            c["schymanski_level"] = "Level_5"
            c["annotation_source"] = "Unannotated"
            c["annotation_rationale"] = ""
        c["sirius_canopus_class"] = ""
        c["elution_profile"] = "chromatographic_peak"

    for f in feat_records.values():
        c = comp_records[f["compound_id"]]
        f["schymanski_level"] = c["schymanski_level"]
        f["annotation_source"] = c["annotation_source"]
        f["sirius_canopus_class"] = ""
        f["elution_profile"] = "chromatographic_peak"
        f["annotation_rationale"] = c["annotation_rationale"]

    # ------------------------------------------------------------------
    # STAGE 1: Pre-Stage Cleanup Fixes (prestage_cleanup_manifest.json)
    # ------------------------------------------------------------------
    prestage_path = T3_DIR / "prestage_cleanup_manifest.json"
    with open(prestage_path, encoding="utf-8") as fh:
        prestage = json.load(fh)

    n_split_feats = 0
    n_drt_demoted = 0
    n_bp59_demoted = 0
    n_bpfmd_demoted = 0

    # 1A. Split LCAT_MC_POS_0010 cleanly -> LCAT_MC_POS_0010 (3.591m/3.470m) + LCAT_MC_POS_0010_S2 (3.086m)
    if "LCAT_MC_POS_0010" in feat_records and "LCAT_MC_POS_0010_S2" not in feat_records:
        parent_f = feat_records["LCAT_MC_POS_0010"]
        s_split_mask = spec_df["spectrum_id"] == "LCAT_MC_SPEC_03365"
        if s_split_mask.any():
            s_row = spec_df[s_split_mask].iloc[0]
            new_fid = "LCAT_MC_POS_0010_S2"
            new_cid = "LCAT_MC_CMP_0007_S2"
            obs_mz_s = float(s_row["obs_prec_mz"])
            obs_rt_s = float(s_row["obs_rt_min"])

            comp_records[new_cid] = {
                "compound_id": new_cid,
                "paper_ids": "",
                "in_original_paper": 0,
                "paper_containers": "",
                "containers_list": "Fisher",
                "n_containers": 1,
                "is_cross_container": 0,
                "polarities": "Pos",
                "n_ion_features": 1,
                "rep_mz": round(obs_mz_s, 5),
                "canonical_rt_dionex_min": round(obs_rt_s, 3),
                "structural_name": "",
                "formula": "C18H24O2",
                "smiles": "",
                "inchikey": "",
                "chemical_class": "Phenolic/alkylphenol C18H24O2 isomer (split from LCAT_MC_POS_0010)",
                "annotation_level": "Tier3_Formula_Confirmed",
                "keller2008_putative_note": "",
                "is_endogenous_lipid_mimic": 0,
                "solvent_overlap_flag": 0,
                "endogenous_analogue_status": "UNANNOTATED_LEACHABLE",
                "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
                "homologue_series_id": "",
                "homologue_step_name": "",
                "quality_grade": "B",
                "library_role": "PRIMARY_MS2_CORE",
                "schymanski_level": "Level_3",
                "annotation_source": "v030_PreStage_Split_msbuddy_Manual",
                "sirius_canopus_class": "",
                "elution_profile": "chromatographic_peak",
                "annotation_rationale": "Split from LCAT_MC_POS_0010 (0.505m same-instrument QEHF bridge); 3.086m C18H24O2 phenolic isomer (107.049/81.070/121.029, msbuddy FDR=0.0007, 100% subformula closure)",
            }
            feat_records[new_fid] = {
                **parent_f,
                "feature_id": new_fid,
                "legacy_v013_feature_id": "",
                "compound_id": new_cid,
                "source_origin": "Fisher_2026_Split_from_LCAT_MC_POS_0010_v030",
                "paper_id": "",
                "in_original_paper": 0,
                "paper_containers": "",
                "containers_list": "Fisher",
                "n_containers": 1,
                "is_cross_container": 0,
                "canonical_mz": round(obs_mz_s, 5),
                "paper_mz": np.nan,
                "canonical_rt_dionex_min": round(obs_rt_s, 3),
                "rt_bruker_min": np.nan,
                "rt_qehf_min": round(obs_rt_s, 3),
                "rt_agilent_min": np.nan,
                "rt_agilent_source": "",
                "rt_exploris_min": parent_f.get("rt_exploris_min", np.nan),
                "rt_exploris_source": parent_f.get("rt_exploris_source", ""),
                "n_platforms_detected": 2,
                "platforms_list": "Thermo_QExactive_HF;Thermo_Exploris240",
                "blank_evidence_tier": "2026_BlankEnriched_in_blank_range_250_1000",
                "is_endogenous_lipid_mimic": 0,
                "endogenous_analogue_status": "UNANNOTATED_LEACHABLE",
                "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
                "confidence_tier": "T2_Verified_UBQ_or_MultiPlat",
                "quality_grade": "B",
                "library_role": "PRIMARY_MS2_CORE",
                "schymanski_level": "Level_3",
                "annotation_source": "v030_PreStage_Split_msbuddy_Manual",
                "sirius_canopus_class": "",
                "elution_profile": "chromatographic_peak",
                "annotation_rationale": comp_records[new_cid]["annotation_rationale"],
            }
            # Re-point LCAT_MC_SPEC_03365 to new_fid and update its precursor_mz to exact obs_mz
            spec_df.loc[s_split_mask, "feature_id"] = new_fid
            spec_df.loc[s_split_mask, "precursor_mz"] = round(obs_mz_s, 5)
            spec_df.loc[s_split_mask, "prec_offset_ppm"] = 0.0
            # Update parent LCAT_MC_POS_0010 rt_qehf_min to 3.591m (remaining Fisher QEHF spectrum)
            parent_f["rt_qehf_min"] = 3.591
            # Add FCE row for new_fid
            parent_fce = fce_map.get(("LCAT_MC_POS_0010", "Fisher"), {})
            fce_map[(new_fid, "Fisher")] = {
                "feature_id": new_fid,
                "container": "Fisher",
                "in_container_paper": 0,
                "container_paper_id": "",
                "n_platforms_in_container": 2,
                "platforms_in_container": "Thermo_QExactive_HF;Thermo_Exploris240",
                "blank_fc": parent_fce.get("blank_fc", 35.25),
                "n_replicates": parent_fce.get("n_replicates", 4),
                "blank_coverage": parent_fce.get("blank_coverage", "in_blank_range_250_1000"),
                "has_ms2": 1,
                "best_ms2_grade_in_container": "B",
            }
            n_split_feats += 1

    # 1A2. Split unrelated co-eluting legacy sibling LCAT_E_POS_1276 (187.1441) out of LCAT_E_CMP_0195 (Dicyclohexylamine 182.1903)
    # 187.1441 is +5.961 Da off Dicyclohexylamine (M=181.183) and NOT an adduct; preserve LCAT_E_CMP_0195 on LCAT_E_POS_0627!
    if "LCAT_E_POS_1276" in feat_records and feat_records["LCAT_E_POS_1276"]["compound_id"] == "LCAT_E_CMP_0195":
        f1276 = feat_records["LCAT_E_POS_1276"]
        new_cid_1276 = "LCAT_MC_CMP_0195_S2"
        comp_records[new_cid_1276] = {
            **comp_records["LCAT_E_CMP_0195"],
            "compound_id": new_cid_1276,
            "paper_ids": clean_str(f1276.get("paper_id", "")),
            "in_original_paper": int(f1276.get("in_original_paper", 0)),
            "rep_mz": round(float(f1276["canonical_mz"]), 5),
            "canonical_rt_dionex_min": round(float(f1276["canonical_rt_dionex_min"]), 3),
            "structural_name": "",
            "formula": "",
            "smiles": "",
            "inchikey": "",
            "chemical_class": "Unannotated",
            "annotation_level": "Unannotated",
            "schymanski_level": "Level_5",
            "annotation_source": "Unannotated",
            "sirius_canopus_class": "",
            "elution_profile": "chromatographic_peak",
            "annotation_rationale": "Split from LCAT_E_CMP_0195 (Dicyclohexylamine M=181.183): 187.1441 (+5.961 Da) is not a Dicyclohexylamine adduct",
            "is_endogenous_lipid_mimic": 0,
            "solvent_overlap_flag": int(f1276.get("solvent_overlap_flag", 0)),
            "endogenous_analogue_status": "UNANNOTATED_LEACHABLE",
            "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
            "homologue_series_id": "",
            "homologue_step_name": "",
        }
        f1276["compound_id"] = new_cid_1276
        f1276["adduct"] = "[M+H]+"
        f1276["schymanski_level"] = "Level_5"
        f1276["annotation_source"] = "Unannotated"
        f1276["annotation_rationale"] = comp_records[new_cid_1276]["annotation_rationale"]
        f1276["recommended_action"] = "EXCLUDE_UNANNOTATED_LEACHABLE"

    # 1B. Demote the 4 remaining same-instrument >0.40m A_High spectra to B4_OffRT
    # Special note on LCAT_MC_POS_1865: LCAT_MC_SPEC_04049 (11.739m sHCD20) is a 213 Da ringing/FMD spectrum
    # while LCAT_MC_SPEC_04048 (12.142m sHCD40) matches Exploris LCAT_MC_SPEC_04047 (110.060/82.065);
    # demote 04049 to B4_OffRT so the true Exploris+QEHF40 Grade A pair is preserved cleanly!
    drt_demote_sids = {"LCAT_MC_SPEC_00619", "LCAT_MC_SPEC_02207", "LCAT_MC_SPEC_01186", "LCAT_MC_SPEC_04049"}
    for item in prestage.get("same_instrument_drt_gt040", []):
        if item["feature_id"] in ("LCAT_MC_POS_0010", "LCAT_MC_POS_1865"):
            continue
        dem = item.get("detail", {}).get("demote_to_B4_OffRT")
        if dem:
            drt_demote_sids.add(dem)
    for sid in sorted(drt_demote_sids):
        m = spec_df["spectrum_id"] == sid
        if m.any() and spec_df.loc[m, "quality_tier"].iloc[0] == "A_High":
            spec_df.loc[m, "quality_tier"] = "B4_OffRT"
            spec_df.loc[m, "spec_quality"] = TIER_TO_SPEC_QUALITY["B4_OffRT"]
            n_drt_demoted += 1

    # 1C. Demote tightened 59.0604-BP + sub-15% FMD/212-Da spectra (9 specs)
    for item in prestage.get("bp59_fmd_212_demotions", []):
        sid = item["spectrum_id"]
        tgt = item["v030_target_tier"]
        m = spec_df["spectrum_id"] == sid
        if m.any() and spec_df.loc[m, "quality_tier"].iloc[0] == "A_High":
            spec_df.loc[m, "quality_tier"] = tgt
            spec_df.loc[m, "spec_quality"] = TIER_TO_SPEC_QUALITY[tgt]
            n_bp59_demoted += 1

    # 1D. Demote BP_is_FMD artifact spectra (8 specs incl. LCAT_E_SPEC_01921)
    for item in prestage.get("bp_is_fmd_demotions", []):
        if item.get("is_maybe_z2_review"):
            continue
        sid = item["spectrum_id"]
        tgt = item["v030_target_tier"]
        m = spec_df["spectrum_id"] == sid
        if m.any() and spec_df.loc[m, "quality_tier"].iloc[0] == "A_High":
            spec_df.loc[m, "quality_tier"] = tgt
            spec_df.loc[m, "spec_quality"] = TIER_TO_SPEC_QUALITY[tgt]
            n_bpfmd_demoted += 1

    # 1E. Sync metadata drift on LCAT_E_POS_0491 and LCAT_MC_POS_1298 (baseline fix before Tier 2 override)
    for item in prestage.get("prescreen_metadata_sync", []):
        cid = item["compound_id"]
        if cid in comp_records and clean_str(comp_records[cid]["annotation_level"]) == "Unannotated":
            comp_records[cid]["annotation_level"] = "Audit_v0.2.0_MS2_Confirmed"
            if comp_records[cid]["chemical_class"].lower().startswith("unannotated"):
                comp_records[cid]["chemical_class"] = "Endogenous lipid mimic (v0.2.0 prescreen)"

    # Recompute spectral counts/grades/roles immediately after pre-stage QC demotions
    recompute_feature_spectral_stats(feat_records, spec_df)
    print(f"Stage 1 Pre-Stage fixes: split={n_split_feats}, drt_demoted={n_drt_demoted}, bp59_demoted={n_bp59_demoted}, bpfmd_demoted={n_bpfmd_demoted}", flush=True)

    # ------------------------------------------------------------------
    # STAGE 2: Policy A3 — Conservative Fisher/Axygen Co-Elution Adduct Grouping
    # ------------------------------------------------------------------
    adg_path = T3_DIR / "v030_adduct_groups.csv"
    n_adg_applied = 0
    n_feats_regrouped = 0
    if adg_path.exists():
        df_adg = pd.read_csv(adg_path)
        for grp_id, gdf in df_adg.groupby("proposed_group_id"):
            fids = [fid for fid in gdf["feature_id"].tolist() if fid in feat_records]
            if len(fids) < 2:
                continue
            # Hard invariant: never merge 2 distinct legacy v0.1.3 LCAT_E_CMP_* compounds
            e_cmps = {feat_records[fid]["compound_id"] for fid in fids if str(feat_records[fid]["compound_id"]).startswith("LCAT_E_CMP_")}
            if len(e_cmps) > 1:
                continue
            anchor_fid = gdf["anchor_feature_id"].iloc[0]
            if e_cmps:
                target_cid = next(iter(e_cmps))
            else:
                # Prefer any already-annotated v0.2.0 compound (e.g., WARN/EXOG or named compound) so we never orphan it!
                cand_cids = list(dict.fromkeys(feat_records[fid]["compound_id"] for fid in fids))
                ann_cids = [
                    c_id for c_id in cand_cids
                    if clean_str(comp_records[c_id].get("structural_name", ""))
                    or comp_records[c_id].get("recommended_action") in ("WARN_QUANT_INTERFERENCE", "EXCLUDE_CONFIRMED_EXOGENOUS")
                ]
                if ann_cids:
                    target_cid = max(
                        ann_cids,
                        key=lambda c_id: (
                            ACTION_PRECEDENCE.get(comp_records[c_id].get("recommended_action", "EXCLUDE_UNANNOTATED_LEACHABLE"), 1),
                            SCHYMANSKI_RANK.get(clean_str(comp_records[c_id].get("schymanski_level", "Level_5")), 1),
                        ),
                    )
                elif anchor_fid in feat_records:
                    target_cid = feat_records[anchor_fid]["compound_id"]
                else:
                    target_cid = feat_records[fids[0]]["compound_id"]

            # Guard against creating duplicate default adduct >1 Da apart inside target_cid
            existing_members = [f for f in feat_records.values() if f["compound_id"] == target_cid and f["feature_id"] not in set(fids)]
            sim_rows = [(f["polarity"], clean_str(f["adduct"]), float(f["canonical_mz"])) for f in existing_members]
            proposed_updates = []
            conflict_def = False
            for _, r in gdf.iterrows():
                fid = r["feature_id"]
                if fid not in feat_records:
                    continue
                f = feat_records[fid]
                inf_ad = clean_str(r["inferred_adduct"])
                cur_ad = clean_str(f["adduct"])
                # Preserve curated non-default adduct if already attached to legacy LCAT_E_CMP_*
                new_ad = cur_ad if (f["compound_id"] == target_cid and target_cid.startswith("LCAT_E_CMP_") and cur_ad not in ("", "[M+H]+", "[M-H]-")) else inf_ad
                sim_rows.append((f["polarity"], new_ad, float(f["canonical_mz"])))
                proposed_updates.append((fid, new_ad))
            # Check no duplicate default adduct >1 Da apart
            for pol in ("Pos", "Neg"):
                def_a = "[M+H]+" if pol == "Pos" else "[M-H]-"
                mzs_def = [m for p, a, m in sim_rows if p == pol and a == def_a]
                if len(mzs_def) >= 2 and (max(mzs_def) - min(mzs_def)) > 1.0:
                    conflict_def = True
            if conflict_def:
                continue

            for fid, new_ad in proposed_updates:
                old_cid = feat_records[fid]["compound_id"]
                if old_cid != target_cid:
                    feat_records[fid]["compound_id"] = target_cid
                    n_feats_regrouped += 1
                feat_records[fid]["adduct"] = new_ad
            n_adg_applied += 1
    print(f"Stage 2 Policy A3 Adduct Grouping: applied={n_adg_applied} groups, regrouped={n_feats_regrouped} features", flush=True)

    # ------------------------------------------------------------------
    # STAGE 3: Policy A4 — Continuous-Eluter Tagging
    # ------------------------------------------------------------------
    bleed_path = T3_DIR / "v030_continuous_eluters.csv"
    bleed_cluster_by_fid = {}
    fids_by_bleed_cluster = defaultdict(list)
    if bleed_path.exists():
        df_bleed = pd.read_csv(bleed_path)
        for _, r in df_bleed.iterrows():
            fid = r["feature_id"]
            if fid in feat_records:
                ep = clean_str(r["elution_profile"]) or "chromatographic_peak"
                feat_records[fid]["elution_profile"] = ep
                bcid = clean_str(r.get("bleed_cluster_id", ""))
                if ep == "continuous_bleed" and bcid:
                    bleed_cluster_by_fid[fid] = bcid
                    fids_by_bleed_cluster[bcid].append(fid)
    n_bleed_f = sum(1 for f in feat_records.values() if f["elution_profile"] == "continuous_bleed")
    print(f"Stage 3 Policy A4 Elution Profile: continuous_bleed={n_bleed_f}, chromatographic_peak={len(feat_records)-n_bleed_f}", flush=True)

    # ------------------------------------------------------------------
    # STAGE 4: Integrate ALL 4 Chemical Annotation Tiers (Strict Policy A2!)
    # ------------------------------------------------------------------
    # Helper to apply an annotation to a feature & its compound respecting precedence & Policy A2
    # Track exact provenance of every NEW promotion to EXCLUDE_CONFIRMED_EXOGENOUS for Policy A2 audit!
    new_exog_promotions = {}   # fid -> (schymanski_level, source, name)
    new_warn_promotions = {}   # fid -> (schymanski_level, source, name)
    disproved_paper_fids = []

    def apply_annotation(
        fid,
        schymanski_level,
        annotation_source,
        structural_name="",
        formula="",
        smiles="",
        inchikey="",
        chemical_class="",
        annotation_level_tag="",
        rationale="",
        action_override=None,
        force_override=False,
    ):
        if fid not in feat_records:
            return False
        assert schymanski_level in VALID_SCHYMANSKI, f"Invalid Schymanski level: {schymanski_level}"
        f = feat_records[fid]
        c = comp_records[f["compound_id"]]

        # Strict Policy A2 Guard: NEVER promote a previously non-EXOG feature to EXCLUDE_CONFIRMED_EXOGENOUS
        # unless schymanski_level is strictly Level_1 or Level_2a!
        if action_override == "EXCLUDE_CONFIRMED_EXOGENOUS":
            if schymanski_level not in ("Level_1", "Level_2a"):
                raise ValueError(
                    f"POLICY A2 VIOLATION BLOCKED on {fid}: cannot promote {schymanski_level} to EXCLUDE_CONFIRMED_EXOGENOUS!"
                )

        cur_rk = SCHYMANSKI_RANK.get(clean_str(f.get("schymanski_level", "Level_5")), 1)
        new_rk = SCHYMANSKI_RANK[schymanski_level]
        if (not force_override) and (new_rk < cur_rk):
            return False
        # Do not overwrite an already-populated same-rank higher-priority annotation unless forced
        if (not force_override) and (new_rk == cur_rk) and clean_str(c.get("structural_name", "")) and schymanski_level in ("Level_1", "Level_2a"):
            return False

        # Validate structure via RDKit
        # Policy: Do NOT attach SMILES/InChIKey for Level_4/Level_5/Discrepancy
        if schymanski_level in ("Level_4", "Level_5", "Unannotated_Paper_Discrepancy"):
            smiles = ""
            inchikey = ""
        v_form, v_smi, v_ik = validate_rdkit_structure(formula, smiles, inchikey)

        f["schymanski_level"] = schymanski_level
        f["annotation_source"] = clean_str(annotation_source)
        if clean_str(rationale):
            f["annotation_rationale"] = clean_str(rationale)

        # Update compound if this feature equals/beats compound's current Schymanski rank or force_override
        c_rk = SCHYMANSKI_RANK.get(clean_str(c.get("schymanski_level", "Level_5")), 1)
        if force_override or (new_rk > c_rk) or (new_rk == c_rk and not clean_str(c.get("structural_name", ""))):
            c["schymanski_level"] = schymanski_level
            c["annotation_source"] = clean_str(annotation_source)
            if clean_str(structural_name) or force_override:
                c["structural_name"] = clean_str(structural_name)
            if v_form or force_override:
                c["formula"] = v_form
            if v_smi or force_override:
                c["smiles"] = v_smi
            if v_ik or force_override:
                c["inchikey"] = v_ik
            if clean_str(chemical_class):
                c["chemical_class"] = clean_str(chemical_class)
            if clean_str(annotation_level_tag):
                c["annotation_level"] = clean_str(annotation_level_tag)
            if clean_str(rationale):
                c["annotation_rationale"] = clean_str(rationale)

        if action_override == "WARN_QUANT_INTERFERENCE":
            f["recommended_action"] = "WARN_QUANT_INTERFERENCE"
            f["is_endogenous_lipid_mimic"] = 1
            c["recommended_action"] = "WARN_QUANT_INTERFERENCE"
            c["is_endogenous_lipid_mimic"] = 1
            new_warn_promotions[fid] = (schymanski_level, annotation_source, clean_str(structural_name))
        elif action_override == "EXCLUDE_CONFIRMED_EXOGENOUS":
            if f["recommended_action"] not in ("WARN_QUANT_INTERFERENCE", "EXCLUDE_SOLVENT_BACKGROUND") or force_override:
                f["recommended_action"] = "EXCLUDE_CONFIRMED_EXOGENOUS"
                if c["recommended_action"] not in ("WARN_QUANT_INTERFERENCE", "EXCLUDE_SOLVENT_BACKGROUND") or force_override:
                    c["recommended_action"] = "EXCLUDE_CONFIRMED_EXOGENOUS"
                if fid not in v020_exog_feat_ids:
                    new_exog_promotions[fid] = (schymanski_level, annotation_source, clean_str(structural_name))
        elif action_override == "EXCLUDE_UNANNOTATED_LEACHABLE" and force_override:
            f["recommended_action"] = "EXCLUDE_UNANNOTATED_LEACHABLE"
            f["is_endogenous_lipid_mimic"] = 0
            c["recommended_action"] = "EXCLUDE_UNANNOTATED_LEACHABLE"
            c["is_endogenous_lipid_mimic"] = 0
        return True

    # ---- 4A. Attach SIRIUS 6.6.4 CANOPUS Classes Across ALL Processed Features (Enrichment Layer) ----
    sirius_parsed_pq = SIRIUS_DIR / "sirius6_parsed_summary.parquet"
    sirius_map = {}
    if sirius_parsed_pq.exists():
        df_sir = pd.read_parquet(sirius_parsed_pq)
        for _, r in df_sir.iterrows():
            fid = clean_str(r.get("feature_id", ""))
            if not fid:
                continue
            sirius_map[fid] = dict(r)
            # Map split alias LCAT_MC_POS_0010_3p09m -> LCAT_MC_POS_0010_S2
            target_fid = "LCAT_MC_POS_0010_S2" if fid == "LCAT_MC_POS_0010_3p09m" else (
                "LCAT_MC_POS_0010" if fid == "LCAT_MC_POS_0010_3p59m" else (
                    "LCAT_E_POS_0491" if fid == "LCAT_E_POS_0491_6p72m" else fid
                )
            )
            if target_fid in feat_records:
                # Build compact CANOPUS class string (prefer NPC class > ClassyFire specific class)
                can_parts = []
                for col in (
                    "canopus_npc_class", "canopus_npc_superclass",
                    "canopus_cf_most_specific", "canopus_cf_class", "canopus_cf_subclass",
                    "npc_class", "npc_superclass", "classyfire_most_specific_class", "classyfire_class", "sirius_canopus_class",
                ):
                    val = clean_str(r.get(col, ""))
                    if val and val not in can_parts:
                        can_parts.append(val)
                        if len(can_parts) >= 2:
                            break
                can_str = " | ".join(can_parts).replace("Spingolipids", "Sphingolipids")
                if can_str:
                    feat_records[target_fid]["sirius_canopus_class"] = can_str
                    cid = feat_records[target_fid]["compound_id"]
                    if not clean_str(comp_records[cid].get("sirius_canopus_class", "")):
                        comp_records[cid]["sirius_canopus_class"] = can_str
        print(f"Stage 4A SIRIUS 6 enrichment loaded: {len(sirius_map)} features parsed, CANOPUS attached to {sum(1 for f in feat_records.values() if f['sirius_canopus_class'])} features", flush=True)
    else:
        print("Stage 4A [WARN] sirius6_parsed_summary.parquet not found!", flush=True)

    # ---- 4B. Tier 1 — Authentic Standards & D1 Negative Disproofs (level1_v020_matches.csv) ----
    l1_matches_csv = L1_DIR / "level1_v020_matches.csv"
    n_l1_strict = 0
    n_l1_ms1rt_l2b = 0
    if l1_matches_csv.exists():
        df_l1m = pd.read_csv(l1_matches_csv)
        for _, r in df_l1m.iterrows():
            fid = clean_str(r["feature_id"])
            cat = clean_str(r["match_category"])
            if fid not in feat_records:
                continue
            cname = clean_str(r["std_chemical_name"])
            cclass = clean_str(r["std_chemical_class"])
            form = clean_str(r["std_formula"])
            smi = clean_str(r["std_smiles"])
            ik = clean_str(r["std_inchikey"])
            src = clean_str(r["std_match_source"])
            note = clean_str(r["evidence_note"])
            ppm = r["ppm_err"]
            drt = r["abs_drt_min"]
            c85 = r["ms2_cos85"]

            if cat == "Negative_Disproof":
                pid = clean_str(feat_records[fid].get("paper_id", ""))
                if pid == "P0072":
                    apply_annotation(
                        fid,
                        schymanski_level="Unannotated_Paper_Discrepancy",
                        annotation_source="Level1_AuthenticStd_NegativeDisproof",
                        structural_name="Unconfirmed (Paper P0072 PPG(12) disproved by Level 1 PPG standard: |dRT|=8.38m, cos=0.00)",
                        formula="", smiles="", inchikey="",
                        chemical_class="Unannotated leachable (Level 1 disproved Paper P0072)",
                        annotation_level_tag="Unannotated_Paper_Discrepancy",
                        rationale=f"Level 1 negative disproof vs authentic PPG(12) std (dionex 3.04m vs P0072 11.42m, cos=0.000, -C4H8 loss): {note}",
                        action_override="EXCLUDE_UNANNOTATED_LEACHABLE",
                        force_override=True,
                    )
                    disproved_paper_fids.append(fid)
                elif pid == "P0071":
                    apply_annotation(
                        fid,
                        schymanski_level="Unannotated_Paper_Discrepancy",
                        annotation_source="Level1_AuthenticStd_NegativeDisproof",
                        structural_name="Unconfirmed (Paper P0071 PPG(6) flagged by Level 1 PPG std: |dRT|=5.16m, PEG 89/133 -> putative C6E6 isomer)",
                        formula="", smiles="", inchikey="",
                        chemical_class="Putative fatty-alcohol ethoxylate C6E6 isomer (Level 1 flagged Paper P0071)",
                        annotation_level_tag="Unannotated_Paper_Discrepancy",
                        rationale=f"Level 1 negative disproof vs authentic PPG(6) std (1.25m vs P0071 6.41m, PEG 89/133 fragments): {note}",
                        action_override="EXCLUDE_UNANNOTATED_LEACHABLE",
                        force_override=True,
                    )
                    disproved_paper_fids.append(fid)
            elif cat in ("Strict_Level1_DirectStdMS2", "Strict_Level1_SameSeries_StdMS1RT_SharedStdMS2"):
                rat = f"Level 1 authentic standard match ({src}, ppm={ppm:+.2f}, |dRT|={drt:.3f}m" + (f", cos85={c85:.3f}" if pd.notna(c85) else "") + ")"
                apply_annotation(
                    fid,
                    schymanski_level="Level_1",
                    annotation_source=f"Level1_AuthenticStd_{src}",
                    structural_name=cname,
                    formula=form, smiles=smi, inchikey=ik,
                    chemical_class=cclass,
                    annotation_level_tag="Level1_AuthenticStd_Confirmed",
                    rationale=rat,
                    action_override="EXCLUDE_CONFIRMED_EXOGENOUS",
                    force_override=True,
                )
                n_l1_strict += 1
            elif cat == "Strict_Level1_StdMS1RT_DiagMS2":
                # Dicyclohexylamine (LCAT_E_POS_0627): applied here as Level_1 (or refined by vetted triage below!)
                rat = f"Authentic ContStd-421 MS1+RT match (ppm={ppm:+.2f}, |dRT|={drt:.3f}m) + diagnostic MS2 (100.112/83.087)"
                apply_annotation(
                    fid,
                    schymanski_level="Level_1",
                    annotation_source="Level1_AuthenticStd_ContStd421",
                    structural_name=cname,
                    formula=form, smiles=smi, inchikey=ik,
                    chemical_class=cclass,
                    annotation_level_tag="Level1_AuthenticStd_Confirmed",
                    rationale=rat,
                    action_override="EXCLUDE_CONFIRMED_EXOGENOUS",
                    force_override=True,
                )
                n_l1_strict += 1
            elif cat in ("Std_MS1RT_DiagMS2", "Std_MS1RT_GradeD"):
                # Linear/Me-capped PDMS matched to oil standard MS1+RT (no dedicated linear std MS2) -> Level_2b
                # STRICT POLICY A2: NEVER promote Level_2b to EXCLUDE_CONFIRMED_EXOGENOUS!
                rat = f"PDMS oil std MS1+RT ({src}, ppm={ppm:+.2f}, |dRT|={drt:.3f}m) + diagnostic siloxane MS2 (no dedicated linear std MS2 -> Level_2b)"
                apply_annotation(
                    fid,
                    schymanski_level="Level_2b",
                    annotation_source=f"Level2b_StdMS1RT_PDMS_{src}",
                    structural_name=cname,
                    formula=form, smiles=smi, inchikey=ik,
                    chemical_class=cclass,
                    annotation_level_tag="Level2b_StdMS1RT_Confirmed",
                    rationale=rat,
                    action_override=None,  # Strictly stays EXCLUDE_UNANNOTATED_LEACHABLE per Policy A2!
                    force_override=False,
                )
                n_l1_ms1rt_l2b += 1
        print(f"Stage 4B Level 1 Standards applied: strict_L1={n_l1_strict}, std_MS1RT_L2b={n_l1_ms1rt_l2b}, disproved_paper={len(disproved_paper_fids)}", flush=True)

    # ---- 4C. Tier 2 — Chemist-Vetted Level 2a & Endogenous Lipid Triage (tier2_l2a_and_lipid_triage.csv) ----
    t2_triage_csv = MANUAL_DIR / "tier2_l2a_and_lipid_triage.csv"
    n_t2_exog = 0
    n_t2_warn = 0
    n_t2_solv_l2a = 0
    n_t2_l2b3 = 0
    if t2_triage_csv.exists():
        df_t2t = pd.read_csv(t2_triage_csv, dtype=str).fillna("")
        for _, r in df_t2t.iterrows():
            fid = clean_str(r.get("feature_id", ""))
            if fid not in feat_records:
                continue
            verdict = clean_str(
                r.get("triage_decision", "") or r.get("triage_verdict", "") or r.get("verdict", "") or r.get("decision", "")
            ).upper()
            if verdict == "SUPERSEDED_BY_L1":
                continue

            schy = clean_str(r.get("curated_schymanski_level", "") or r.get("schymanski_level", "")) or "Level_3"
            if schy not in VALID_SCHYMANSKI:
                schy = "Level_2a" if "2a" in schy.lower() else ("Level_1" if "1" in schy else ("Level_2b" if "2b" in schy.lower() else "Level_3"))
            src = clean_str(r.get("annotation_source", "") or r.get("tier2_best_db", "") or r.get("source_db", "")) or "Level2a_OpenSpectralLib"
            sname = clean_str(r.get("curated_structural_name", "") or r.get("structural_name", "") or r.get("compound_name", ""))
            form = clean_str(r.get("curated_formula", "") or r.get("formula", ""))
            smi = clean_str(r.get("curated_smiles", "") or r.get("smiles", ""))
            ik = clean_str(r.get("curated_inchikey", "") or r.get("inchikey", ""))
            ccls = clean_str(r.get("curated_chemical_class", "") or r.get("chemical_class", ""))
            rat = clean_str(r.get("rationale", "") or r.get("annotation_rationale", ""))
            rec_act = clean_str(r.get("recommended_v030_action", "") or r.get("recommended_action", ""))

            promote_exog = clean_str(r.get("promote_to_exog", "")).lower() in ("true", "1", "yes")
            promote_warn = (
                clean_str(r.get("promote_to_warn", "")).lower() in ("true", "1", "yes")
                or rec_act == "WARN_QUANT_INTERFERENCE"
                or "WARN" in verdict
            )

            if promote_warn:
                apply_annotation(
                    fid,
                    schymanski_level=schy,
                    annotation_source=src,
                    structural_name=sname, formula=form, smiles=smi, inchikey=ik,
                    chemical_class=ccls or "Endogenous lipid mimic (v0.3.0 triage)",
                    annotation_level_tag=f"v0.3.0_{schy}_Endogenous_Confirmed",
                    rationale=rat,
                    action_override="WARN_QUANT_INTERFERENCE",
                    force_override=(fid in ("LCAT_E_POS_0491", "LCAT_MC_POS_1298", "LCAT_MC_POS_0010_S2", "LCAT_MC_POS_0010")),
                )
                n_t2_warn += 1
            elif promote_exog and schy in ("Level_1", "Level_2a") and rec_act == "EXCLUDE_SOLVENT_BACKGROUND":
                # Keep EXCLUDE_SOLVENT_BACKGROUND action while attaching vetted Level_2a identity!
                apply_annotation(
                    fid,
                    schymanski_level=schy,
                    annotation_source=src,
                    structural_name=sname, formula=form, smiles=smi, inchikey=ik,
                    chemical_class=ccls or "Solvent-overlapping confirmed synthetic additive",
                    annotation_level_tag=f"v0.3.0_{schy}_SolventOverlap_Confirmed",
                    rationale=rat,
                    action_override=None,
                    force_override=False,
                )
                n_t2_solv_l2a += 1
            elif promote_exog and schy in ("Level_1", "Level_2a") and rec_act == "EXCLUDE_CONFIRMED_EXOGENOUS":
                apply_annotation(
                    fid,
                    schymanski_level=schy,
                    annotation_source=src,
                    structural_name=sname, formula=form, smiles=smi, inchikey=ik,
                    chemical_class=ccls or "Confirmed synthetic plastic/labware additive",
                    annotation_level_tag=f"v0.3.0_{schy}_Confirmed",
                    rationale=rat,
                    action_override="EXCLUDE_CONFIRMED_EXOGENOUS",
                    force_override=(fid in ("LCAT_MC_POS_0010", "LCAT_E_POS_0627")),
                )
                n_t2_exog += 1
            elif schy in ("Level_2b", "Level_3", "Level_4"):
                # Vetted informative Level 2b/3/4 annotation on rejected/downgraded rows — strictly NO EXOG promotion (Policy A2!)
                apply_annotation(
                    fid,
                    schymanski_level=schy,
                    annotation_source=src,
                    structural_name=sname, formula=form, smiles=smi, inchikey=ik,
                    chemical_class=ccls,
                    annotation_level_tag=f"v0.3.0_{schy}_TriageInformative",
                    rationale=rat,
                    action_override=None,
                    force_override=False,
                )
                n_t2_l2b3 += 1
        print(
            f"Stage 4C Tier 2 Chemist Triage applied: exog_L1_L2a={n_t2_exog}, solv_L2a={n_t2_solv_l2a}, "
            f"warn_endo={n_t2_warn}, informative_L2b_L3_L4={n_t2_l2b3}",
            flush=True,
        )
    else:
        print("Stage 4C [WARN] tier2_l2a_and_lipid_triage.csv not found!", flush=True)

    # ---- 4D. Manual Elucidation — Continuous Eluters (Propagate Across All RT Slices!) ----
    ce_csv = MANUAL_DIR / "continuous_eluters_elucidated.csv"
    n_ce_propagated = 0
    if ce_csv.exists():
        df_ce = pd.read_csv(ce_csv, dtype=str).fillna("")
        for _, r in df_ce.iterrows():
            bcid = clean_str(r.get("bleed_cluster_id", ""))
            rep_fid = clean_str(r.get("rep_feature_id", "") or r.get("feature_id", ""))
            target_fids = list(fids_by_bleed_cluster.get(bcid, []))
            if not target_fids and rep_fid in bleed_cluster_by_fid:
                target_fids = list(fids_by_bleed_cluster.get(bleed_cluster_by_fid[rep_fid], []))
            if not target_fids and rep_fid in feat_records:
                target_fids = [rep_fid]
            if not target_fids:
                continue

            schy = clean_str(r.get("curated_schymanski_level", "") or r.get("schymanski_level", "")) or "Level_3"
            if schy not in VALID_SCHYMANSKI:
                schy = "Level_3"
            src = clean_str(r.get("annotation_source", "")) or "Manual_ContinuousEluter_v030"
            if schy == "Level_2a" and src == "ContinuousEluter_ManualChemist_Tier3":
                src = "Level2a_ContinuousEluter_ManualChemist"
            sname = clean_str(r.get("curated_structural_name", "") or r.get("structural_name", ""))
            form = clean_str(r.get("curated_formula", "") or r.get("formula", ""))
            smi = clean_str(r.get("curated_smiles", "") or r.get("smiles", ""))
            ik = clean_str(r.get("curated_inchikey", "") or r.get("inchikey", ""))
            ccls = clean_str(r.get("curated_chemical_class", "") or r.get("chemical_class", ""))
            rat = clean_str(r.get("rationale", "") or r.get("annotation_rationale", ""))
            req_act = clean_str(r.get("recommended_v030_action", "") or r.get("recommended_action", "") or r.get("action", ""))
            preserve_warn = clean_str(r.get("preserve_existing_v020_warn", "")).lower() in ("true", "1", "yes")

            # Policy A2 guard: continuous eluter Level_2b/3/4 NEVER promotes to EXOG
            act_ov = None
            if req_act == "WARN_QUANT_INTERFERENCE":
                act_ov = "WARN_QUANT_INTERFERENCE"
            elif req_act == "EXCLUDE_CONFIRMED_EXOGENOUS" and schy in ("Level_1", "Level_2a"):
                act_ov = "EXCLUDE_CONFIRMED_EXOGENOUS"

            for tfid in target_fids:
                if preserve_warn and feat_records[tfid]["recommended_action"] == "WARN_QUANT_INTERFERENCE":
                    continue
                if apply_annotation(
                    tfid,
                    schymanski_level=schy,
                    annotation_source=src,
                    structural_name=sname, formula=form, smiles=smi, inchikey=ik,
                    chemical_class=ccls,
                    annotation_level_tag=f"v0.3.0_{schy}_ContinuousBleed",
                    rationale=f"[Continuous bleed {bcid}] {rat}".strip(),
                    action_override=act_ov,
                    force_override=False,
                ):
                    n_ce_propagated += 1
        print(f"Stage 4D Continuous-Eluter Manual Elucidation propagated: {n_ce_propagated} RT-slice features", flush=True)

    # ---- 4E. Manual Elucidation — Top IDF-Louvain Hubs #1-#25 (+ Solved Members) & #26-#50 ----
    hub_members = defaultdict(list)
    pkts_pq = T3_DIR / "priority_hubs_and_evidence_packets.parquet"
    if pkts_pq.exists():
        df_pkts = pd.read_parquet(pkts_pq)
        for _, r in df_pkts.iterrows():
            hub_members[clean_str(r["hub_id"])].append(clean_str(r["feature_id"]))

    n_hub_feat_applied = 0
    n_hub_fam_applied = 0

    # Pass 1: Feature-level solved members FIRST (hubs_01_25_solved_members.csv + hubs_26_50 feature rows)
    for hfile in [MANUAL_DIR / "hubs_01_25_solved_members.csv", MANUAL_DIR / "hubs_26_50_elucidated.csv"]:
        if not hfile.exists():
            print(f"Stage 4E [WARN] Missing {hfile.name}", flush=True)
            continue
        df_h = pd.read_csv(hfile, dtype=str).fillna("")
        for _, r in df_h.iterrows():
            scope = clean_str(r.get("apply_scope", "") or r.get("scope", "")).lower()
            fid = clean_str(r.get("feature_id", ""))
            if scope == "hub" or not fid or fid not in feat_records:
                continue
            hid = clean_str(r.get("hub_id", ""))
            schy = clean_str(r.get("curated_schymanski_level", "") or r.get("schymanski_level", "")) or "Level_3"
            if schy not in VALID_SCHYMANSKI:
                schy = "Level_3"
            src = clean_str(r.get("annotation_source", "")) or "Manual_Hub_SIRIUS6_v030"
            sname = clean_str(r.get("curated_structural_name", "") or r.get("structural_name", ""))
            form = clean_str(r.get("curated_formula", "") or r.get("formula", ""))
            smi = clean_str(r.get("curated_smiles", "") or r.get("smiles", ""))
            ik = clean_str(r.get("curated_inchikey", "") or r.get("inchikey", ""))
            ccls = clean_str(r.get("curated_chemical_class", "") or r.get("chemical_class", ""))
            rat = clean_str(r.get("rationale", "") or r.get("annotation_rationale", ""))
            req_act = clean_str(r.get("recommended_v030_action", "") or r.get("recommended_action", ""))
            # Strict Policy A2: Hub elucidations NEVER promote to EXOG; ONLY WARN if verified endogenous lipid!
            act_ov = "WARN_QUANT_INTERFERENCE" if req_act == "WARN_QUANT_INTERFERENCE" else None
            if apply_annotation(
                fid,
                schymanski_level=schy,
                annotation_source=src,
                structural_name=sname, formula=form, smiles=smi, inchikey=ik,
                chemical_class=ccls,
                annotation_level_tag=f"v0.3.0_{schy}_ManualHubMember",
                rationale=f"[{hid}] {rat}".strip(),
                action_override=act_ov,
                force_override=False,
            ):
                n_hub_feat_applied += 1

    # Pass 2: Hub-level family annotations (hubs_01_25_elucidated.csv + hubs_26_50 hub rows)
    for hfile in [MANUAL_DIR / "hubs_01_25_elucidated.csv", MANUAL_DIR / "hubs_26_50_elucidated.csv"]:
        if not hfile.exists():
            continue
        df_h = pd.read_csv(hfile, dtype=str).fillna("")
        for _, r in df_h.iterrows():
            scope = clean_str(r.get("apply_scope", "") or r.get("scope", "")).lower()
            fid = clean_str(r.get("feature_id", ""))
            if hfile.name == "hubs_26_50_elucidated.csv" and scope != "hub":
                continue
            hid = clean_str(r.get("hub_id", ""))
            if not hid or hid not in hub_members:
                continue
            schy = clean_str(r.get("curated_schymanski_level", "") or r.get("schymanski_level", "")) or "Level_3"
            if schy not in VALID_SCHYMANSKI:
                schy = "Level_3"
            src = clean_str(r.get("annotation_source", "")) or "Manual_Hub_SIRIUS6_v030"
            sname = clean_str(r.get("curated_hub_name", "") or r.get("curated_structural_name", "") or r.get("structural_name", ""))
            # Only propagate single formula (and SMILES for single-compound Level_2b hub like HUB_030) when explicitly populated!
            form = clean_str(r.get("curated_formula", "") or r.get("formula", ""))
            smi = clean_str(r.get("smiles", "")) if (form and schy == "Level_2b") else ""
            ik = clean_str(r.get("inchikey", "")) if smi else ""
            ccls = clean_str(r.get("curated_chemical_class", "") or r.get("chemical_class", ""))
            rat = clean_str(r.get("rationale", "") or r.get("annotation_rationale", ""))
            req_act = clean_str(r.get("recommended_v030_action", "") or r.get("recommended_action", ""))
            act_ov = "WARN_QUANT_INTERFERENCE" if req_act == "WARN_QUANT_INTERFERENCE" else None

            # Use Level_2b ONLY for single-compound exact-formula hubs (e.g. HUB_030 Irgaclear XT 386); multi-mass family fallback uses Level_3
            fam_schy = schy if (form and schy == "Level_2b") else (schy if schy in ("Level_3", "Level_4") else "Level_3")
            for mfid in hub_members[hid]:
                if apply_annotation(
                    mfid,
                    schymanski_level=fam_schy,
                    annotation_source=src,
                    structural_name=sname,
                    formula=form, smiles=smi, inchikey=ik,
                    chemical_class=ccls,
                    annotation_level_tag=f"v0.3.0_{fam_schy}_ManualHubFamily",
                    rationale=f"[{hid} family] {rat}".strip(),
                    action_override=act_ov,
                    force_override=False,
                ):
                    n_hub_fam_applied += 1
    print(f"Stage 4E Manual Hubs #1-#50 applied: solved_members={n_hub_feat_applied}, hub_family_fill={n_hub_fam_applied}", flush=True)

    # ---- 4F. Tier 3 Automated Enrichment (Custom Si/PDMS, Polymer KMD, SIRIUS 6 Formula/CANOPUS, msbuddy FDR<=0.10) ----
    n_si_l3 = 0
    n_sirius_l34 = 0
    n_msb_l4 = 0
    n_kmd_prop = 0

    kmd_pq = T3_DIR / "tier3_kmd_si_motifs_6434.parquet"
    if kmd_pq.exists():
        df_kmd = pd.read_parquet(kmd_pq)
        for _, r in df_kmd.iterrows():
            fid = clean_str(r["feature_id"])
            if fid not in feat_records:
                continue
            cid = feat_records[fid]["compound_id"]
            c = comp_records[cid]
            # Propagate polymer KMD chain ID onto compounds lacking legacy Eppendorf homologue_series_id
            kchains = clean_str(r.get("kmd_chains", ""))
            if kchains and not clean_str(c.get("homologue_series_id", "")):
                # Prefer specific polymer chains: PDMS > PEG > PPG > PP > C2H4 > CH2
                parts = [p.strip() for p in kchains.split(";") if p.strip()]
                pref_order = ("KMD_PDMS_", "KMD_PEG_", "KMD_PPG_", "KMD_PP_", "KMD_C2H4_", "KMD_CH2_")
                chosen = None
                for pref in pref_order:
                    for p in parts:
                        if p.startswith(pref):
                            chosen = p.split("(")[0]
                            break
                    if chosen:
                        break
                if chosen:
                    step_map = {
                        "KMD_PDMS_": "Me2SiO(74.01879)",
                        "KMD_PEG_": "C2H4O(44.02621)",
                        "KMD_PPG_": "C3H6O(58.04186)",
                        "KMD_PP_": "C3H6(42.04695)",
                        "KMD_C2H4_": "C2H4(28.03130)",
                        "KMD_CH2_": "CH2(14.01565)",
                    }
                    step_lbl = next((v for k, v in step_map.items() if chosen.startswith(k)), "")
                    c["homologue_series_id"] = chosen
                    c["homologue_step_name"] = step_lbl
                    n_kmd_prop += 1

            # Custom Si/PDMS formula confirmation -> Level_3 (strictly NO EXOG promotion!)
            si_name = clean_str(r.get("si_engine_match_name", ""))
            si_form = clean_str(r.get("si_engine_formula", ""))
            if si_name and si_form and feat_records[fid]["schymanski_level"] in ("Level_4", "Level_5"):
                ppm_s = r.get("si_engine_ppm", 0.0)
                if apply_annotation(
                    fid,
                    schymanski_level="Level_3",
                    annotation_source="Tier3_Custom_Si_PDMS_Engine",
                    structural_name=f"{si_name} (putative Si-engine)",
                    formula=si_form, smiles="", inchikey="",
                    chemical_class="Organosiloxane / PDMS polymer",
                    annotation_level_tag="Tier3_SiEngine_Level3",
                    rationale=f"Custom Si/PDMS engine ({si_name}, {si_form}, {ppm_s:+.2f} ppm, {int(r.get('pdms_diag_ion_count', 0))} diag Si ions)",
                    action_override=None,
                    force_override=False,
                ):
                    n_si_l3 += 1

    # SIRIUS 6 CSI:FingerID / CANOPUS / Formula fill on remaining Level_5 (or Level_4 formula upgrade)
    for fid, sr in sirius_map.items():
        target_fid = "LCAT_MC_POS_0010_S2" if fid == "LCAT_MC_POS_0010_3p09m" else (
            "LCAT_MC_POS_0010" if fid == "LCAT_MC_POS_0010_3p59m" else (
                "LCAT_E_POS_0491" if fid == "LCAT_E_POS_0491_6p72m" else fid
            )
        )
        if target_fid not in feat_records:
            continue
        cur_schy = feat_records[target_fid]["schymanski_level"]
        if cur_schy not in ("Level_4", "Level_5"):
            continue
        s_form = clean_str(sr.get("sirius_top_formula", "") or sr.get("molecular_formula", "") or sr.get("formula", ""))
        try:
            s_ppm = abs(float(sr.get("precursor_ppm_err"))) if pd.notna(sr.get("precursor_ppm_err")) else 0.0
        except Exception:
            s_ppm = 99.0
        if s_ppm > 5.0 or not FORMULA_RE.match(s_form):
            s_form = ""
        can_cls = clean_str(feat_records[target_fid].get("sirius_canopus_class", ""))
        csi_name = clean_str(sr.get("csi_top_name", "") or sr.get("structure_name", ""))
        csi_db = clean_str(sr.get("csi_db_matched", "") or sr.get("csi_suspect_dbs", ""))
        in_pc = str(sr.get("csi_in_plastchem_or_mpleach", "")).lower() in ("true", "1")
        in_lmsd = str(sr.get("csi_in_lmsd", "")).lower() in ("true", "1")
        try:
            cos_conf = float(sr.get("cosmic_confidence_exact") if pd.notna(sr.get("cosmic_confidence_exact")) else (sr.get("cosmic_confidence_approx") or 0.0))
            if math.isnan(cos_conf):
                cos_conf = 0.0
        except Exception:
            cos_conf = 0.0
        try:
            zod_sc = float(sr.get("zodiac_score")) if pd.notna(sr.get("zodiac_score")) else 0.0
            if math.isnan(zod_sc):
                zod_sc = 0.0
        except Exception:
            zod_sc = 0.0

        # If high-confidence CSI:FingerID + PlastChemV030/NORMAN OR high-confidence CANOPUS class -> Level_3
        if s_form and can_cls and (cos_conf >= 0.50 or in_pc or ("PlastChem" in csi_db) or ("NORMAN" in csi_db)):
            lbl_name = (
                f"{csi_name} (SIRIUS6/CSI putative)"
                if (csi_name and cos_conf >= 0.60 and not in_lmsd)
                else f"{can_cls.split('|')[0].strip()} [{s_form}]"
            )
            if apply_annotation(
                target_fid,
                schymanski_level="Level_3",
                annotation_source="Tier3_SIRIUS6_CANOPUS_CSI",
                structural_name=lbl_name,
                formula=s_form, smiles="", inchikey="",
                chemical_class=can_cls,
                annotation_level_tag="Tier3_SIRIUS6_Level3",
                rationale=f"SIRIUS 6.6.4 formula={s_form} (ZODIAC={zod_sc:.2f}, err={s_ppm:.2f} ppm), CANOPUS={can_cls}" + (f", CSI={csi_name} ({csi_db}, COSMIC={cos_conf:.2f})" if csi_name else ""),
                action_override=None,
                force_override=False,
            ):
                n_sirius_l34 += 1
        elif s_form and cur_schy == "Level_5":
            if apply_annotation(
                target_fid,
                schymanski_level="Level_4",
                annotation_source="Tier3_SIRIUS6_Formula",
                structural_name="",
                formula=s_form, smiles="", inchikey="",
                chemical_class=can_cls or comp_records[feat_records[target_fid]["compound_id"]]["chemical_class"],
                annotation_level_tag="Tier3_SIRIUS6_Level4",
                rationale=f"SIRIUS 6.6.4 formula={s_form} (ZODIAC={zod_sc:.2f}, err={s_ppm:.2f} ppm)" + (f"; CANOPUS={can_cls}" if can_cls else ""),
                action_override=None,
                force_override=False,
            ):
                n_sirius_l34 += 1

    # msbuddy 2.1.2 high-confidence formulas (FDR <= 0.10 & subformula closure >= 0.60) -> Level_4 on remaining Level_5!
    msb_pq = T3_DIR / "tier3_msbuddy_priority.parquet"
    if msb_pq.exists():
        df_msb = pd.read_parquet(msb_pq)
        for _, r in df_msb.iterrows():
            if clean_str(r["query_id"]) != clean_str(r["feature_id"]):
                continue
            fid = clean_str(r["feature_id"])
            if fid not in feat_records or feat_records[fid]["schymanski_level"] != "Level_5":
                continue
            form = clean_str(r.get("msbuddy_formula", ""))
            fdr = r.get("msbuddy_fdr", None)
            cl = r.get("subform_closure_frac", None)
            if form and pd.notna(fdr) and float(fdr) <= 0.10 and (pd.isna(cl) or float(cl) >= 0.60):
                ad_u = clean_str(r.get("adduct_used", ""))
                ppm_e = r.get("msbuddy_ppm_err", 0.0)
                if apply_annotation(
                    fid,
                    schymanski_level="Level_4",
                    annotation_source="Tier3_msbuddy_v2.1.2",
                    structural_name="",
                    formula=form, smiles="", inchikey="",
                    chemical_class="",
                    annotation_level_tag="Tier3_msbuddy_Level4",
                    rationale=f"msbuddy 2.1.2 formula={form} ({ad_u}, FDR={float(fdr):.4f}, err={float(ppm_e):+.2f} ppm, closure={float(cl):.2f})" if pd.notna(cl) else f"msbuddy 2.1.2 formula={form} ({ad_u}, FDR={float(fdr):.4f})",
                    action_override=None,
                    force_override=False,
                ):
                    n_msb_l4 += 1

    # Fill missing formula onto Level_3 hub-annotated features from msbuddy (FDR<=0.10) or SIRIUS 6 if compound formula still empty
    msb_by_f = {}
    if msb_pq.exists():
        df_msb = pd.read_parquet(msb_pq)
        msb_by_f = {clean_str(r["feature_id"]): r for _, r in df_msb.iterrows() if clean_str(r["query_id"]) == clean_str(r["feature_id"])}
        for fid, f in feat_records.items():
            if f["schymanski_level"] == "Level_3":
                c = comp_records[f["compound_id"]]
                if c["schymanski_level"] == "Level_3" and not clean_str(c.get("formula", "")):
                    # Try SIRIUS first (<=5 ppm), then msbuddy FDR<=0.10
                    srow = sirius_map.get(fid, {})
                    sf = clean_str(srow.get("sirius_top_formula", "") or srow.get("molecular_formula", ""))
                    try:
                        sppm = abs(float(srow.get("precursor_ppm_err"))) if pd.notna(srow.get("precursor_ppm_err")) else 99.0
                    except Exception:
                        sppm = 99.0
                    if sf and sppm <= 5.0 and FORMULA_RE.match(sf):
                        c["formula"] = sf
                    elif fid in msb_by_f:
                        mr = msb_by_f[fid]
                        mf = clean_str(mr.get("msbuddy_formula", ""))
                        if mf and FORMULA_RE.match(mf) and pd.notna(mr.get("msbuddy_fdr")) and float(mr["msbuddy_fdr"]) <= 0.10:
                            c["formula"] = mf

    # Curated Level_3 elucidation for Decoy FP #3 LCAT_MC_CMP_2190 (LCAT_MC_POS_2193 482.4576 [M+H]+ & LCAT_MC_POS_4221 504.4395 [M+Na]+)
    if "LCAT_MC_POS_2193" in feat_records:
        apply_annotation(
            "LCAT_MC_POS_2193",
            schymanski_level="Level_3",
            annotation_source="Manual_DecoyFP_Audit_v030",
            structural_name="Alkoxylated/ethoxylated alkylamine leachable (C30H59NO3; 426->454->482 +C2H4 ladder)",
            formula="C30H59NO3",
            smiles="",
            inchikey="",
            chemical_class="plastic_ethoxylated_alkylamine",
            annotation_level_tag="v0.3.0_Level_3_ManualCurated",
            rationale="Fisher-only synthetic alkoxylated/ethoxylated alkylamine (482.4576 [M+H]+ +1.6 ppm & 504.4395 [M+Na]+ +1.5 ppm; +C2H4 ladder 426->454->482, overrides SIRIUS Ergostane steroids FP); Policy A2 EXCLUDE_UNANNOTATED_LEACHABLE",
            action_override=None,
            force_override=True,
        )

    print(f"Stage 4F Tier 3 Automated: KMD_propagated={n_kmd_prop}, Si_L3={n_si_l3}, SIRIUS_L3_L4={n_sirius_l34}, msbuddy_L4={n_msb_l4}", flush=True)

    # ------------------------------------------------------------------
    # STAGE 5: Reconcile Compound Aggregates, Adduct/Formula Mass Audit, Homologue Monotonicity & Export 8 Tables
    # ------------------------------------------------------------------
    # Curated compound formula fix for LCAT_E_CMP_0011 (C20H40O -> C20H42O2; resolves all 8 adduct ions 279/297/315/337/353/359/629/651 to <3.2 ppm!)
    if "LCAT_E_CMP_0011" in comp_records and clean_str(comp_records["LCAT_E_CMP_0011"].get("formula", "")) == "C20H40O":
        comp_records["LCAT_E_CMP_0011"]["formula"] = "C20H42O2"
        comp_records["LCAT_E_CMP_0011"]["structural_name"] = "C20H42O2 branched polyolefin diol / hydroxy-ether (315.326 [M+H]+, 297.315 [M-H2O+H]+, 279.305 [M-2H2O+H]+)"
        comp_records["LCAT_E_CMP_0011"]["annotation_rationale"] = (
            clean_str(comp_records["LCAT_E_CMP_0011"].get("annotation_rationale", ""))
            + " [Corrected neutral formula C20H40O -> C20H42O2 matching 315.326 [M+H]+, 297.315 [M-H2O+H]+, 279.305 [M-2H2O+H]+, 337.307 [M+Na]+, 353.282 [M+K]+, 651.627 [2M+Na]+]"
        ).strip()

    recompute_feature_spectral_stats(feat_records, spec_df)

    feats_by_cid = defaultdict(list)
    for f in feat_records.values():
        feats_by_cid[f["compound_id"]].append(f)

    active_cids = [cid for cid in comp_records if cid in feats_by_cid]
    # Hard invariant: 100% of legacy v0.1.3 LCAT_E_CMP_* preserved!
    active_e_cmps = {cid for cid in active_cids if str(cid).startswith("LCAT_E_CMP_")}
    assert active_e_cmps == v013_e_cmp_ids, f"v0.1.3 LCAT_E_CMP_* drift: missing={v013_e_cmp_ids - active_e_cmps}"
    assert v020_feat_ids.issubset(set(feat_records.keys())), f"v0.2.0 feature_id drift: missing={v020_feat_ids - set(feat_records.keys())}"

    n_adducts_resolved = 0
    n_formulas_cleared_mismatch = 0
    n_formulas_recovered_msb = 0
    n_l4_downgraded_l5 = 0
    n_sib_set_generic = 0

    for cid in active_cids:
        flist = feats_by_cid[cid]
        c = comp_records[cid]
        c["n_ion_features"] = len(flist)
        c["polarities"] = ";".join(sorted({f["polarity"] for f in flist}))
        c["paper_ids"] = ";".join(sorted({p for f in flist for p in clean_str(f["paper_id"]).split(";") if p}))
        c["in_original_paper"] = 1 if bool(c["paper_ids"]) else 0
        c["paper_containers"] = sort_containers([pc for f in flist for pc in clean_str(f["paper_containers"]).split(";") if pc])
        c["containers_list"] = sort_containers([cn for f in flist for cn in clean_str(f["containers_list"]).split(";") if cn])
        c["n_containers"] = len([x for x in c["containers_list"].split(";") if x])
        c["is_cross_container"] = 1 if c["n_containers"] >= 2 else 0
        c["quality_grade"] = max((f["quality_grade"] for f in flist), key=lambda g: GRADE_RANK[g])
        c["library_role"] = max((f["library_role"] for f in flist), key=lambda r: ROLE_RANK[r])
        c["solvent_overlap_flag"] = 1 if any(bool(f["solvent_overlap_flag"]) for f in flist) else 0
        c["is_endogenous_lipid_mimic"] = 1 if (bool(c["is_endogenous_lipid_mimic"]) or any(bool(f["is_endogenous_lipid_mimic"]) for f in flist)) else 0

        # Best Schymanski level across member features
        best_f_schy = max(flist, key=lambda x: SCHYMANSKI_RANK.get(clean_str(x["schymanski_level"]), 1))
        if SCHYMANSKI_RANK.get(clean_str(best_f_schy["schymanski_level"]), 1) > SCHYMANSKI_RANK.get(clean_str(c["schymanski_level"]), 1):
            c["schymanski_level"] = best_f_schy["schymanski_level"]
            c["annotation_source"] = best_f_schy["annotation_source"]
        # Propagate compound's best Schymanski level onto co-eluting adduct features lacking higher level
        for f in flist:
            if SCHYMANSKI_RANK.get(clean_str(c["schymanski_level"]), 1) > SCHYMANSKI_RANK.get(clean_str(f["schymanski_level"]), 1):
                f["schymanski_level"] = c["schymanski_level"]
                f["annotation_source"] = c["annotation_source"]
                if not clean_str(f["annotation_rationale"]):
                    f["annotation_rationale"] = c["annotation_rationale"]

        # Elution profile on compound
        n_bl = sum(1 for f in flist if f["elution_profile"] == "continuous_bleed")
        c["elution_profile"] = "continuous_bleed" if (n_bl > 0 and n_bl * 2 >= len(flist)) else "chromatographic_peak"

        # CANOPUS class propagation + upstream typo sanitization ("Spingolipids" -> "Sphingolipids")
        if not clean_str(c.get("sirius_canopus_class", "")):
            for f in flist:
                if clean_str(f.get("sirius_canopus_class", "")):
                    c["sirius_canopus_class"] = f["sirius_canopus_class"]
                    break
        for col_san in ("sirius_canopus_class", "chemical_class", "annotation_rationale"):
            if col_san in c and isinstance(c[col_san], str) and "Spingolipids" in c[col_san]:
                c[col_san] = c[col_san].replace("Spingolipids", "Sphingolipids")
        for f in flist:
            for col_san in ("sirius_canopus_class", "annotation_rationale"):
                if col_san in f and isinstance(f[col_san], str) and "Spingolipids" in f[col_san]:
                    f[col_san] = f[col_san].replace("Spingolipids", "Sphingolipids")

        # Validate final compound structure with RDKit
        v_form, v_smi, v_ik = validate_rdkit_structure(c.get("formula", ""), c.get("smiles", ""), c.get("inchikey", ""))
        c["formula"], c["smiles"], c["inchikey"] = v_form, v_smi, v_ik

        # Deterministic Adduct-vs-Formula Resolution & Zero-Contradiction Guard (<=10 ppm!)
        if c["formula"]:
            nmass = calc_formula_exact_mass(c["formula"])
            # Guard z=1 automated msbuddy/SIRIUS formula mistakenly applied to a z=2 / dimer compound (e.g. LCAT_E_CMP_0015)
            has_z2_mismatch = (
                c["schymanski_level"] in ("Level_3", "Level_4")
                and any(int(f.get("charge", 1)) == 2 for f in flist)
                and any(float(f["canonical_mz"]) > 1.5 * nmass for f in flist)
            )
            if np.isnan(nmass) or has_z2_mismatch:
                c["annotation_rationale"] = (clean_str(c.get("annotation_rationale", "")) + f" [Cleared z=1 formula {c['formula']} on z=2 compound]").strip()
                c["formula"] = ""
                c["smiles"] = ""
                c["inchikey"] = ""
                n_formulas_cleared_mismatch += 1
            else:
                res_list = []
                for f in flist:
                    res = resolve_best_adduct(nmass, float(f["canonical_mz"]), f["polarity"], f.get("adduct", ""), tol_ppm=10.0)
                    res_list.append((f, res))
                n_ok = sum(1 for _, res in res_list if res is not None)
                if c["schymanski_level"] in ("Level_1", "Level_2a"):
                    for f, res in res_list:
                        assert res is not None, (
                            f"Level_1/2a adduct-formula mismatch on {f['feature_id']} ({cid}): "
                            f"mz={f['canonical_mz']}, formula={c['formula']} (M={nmass:.4f}), cur_adduct={f['adduct']}"
                        )
                        new_ad, new_z, _ = res
                        if f["adduct"] != new_ad or int(f["charge"]) != int(new_z):
                            f["adduct"] = new_ad
                            f["charge"] = int(new_z)
                            n_adducts_resolved += 1
                else:
                    # Level_2b / Level_3 / Level_4:
                    # Before clearing a mismatched Level_4 formula (e.g., SIRIUS [M+NH4]+ N-swap on EBS bisamides / C17H35NO / C23H45NO2 / C73H108O13),
                    # try msbuddy (FDR<=0.10) fallback if it resolves ALL compound members within <=10 ppm!
                    msb_recovered = False
                    if c["schymanski_level"] == "Level_4" and n_ok < len(flist):
                        for f_cand in flist:
                            mr = msb_by_f.get(f_cand["feature_id"])
                            if mr is None:
                                continue
                            mf = clean_str(mr.get("msbuddy_formula", ""))
                            mfdr = mr.get("msbuddy_fdr", None)
                            if not mf or not FORMULA_RE.match(mf) or pd.isna(mfdr) or float(mfdr) > 0.10:
                                continue
                            mm = calc_formula_exact_mass(mf)
                            if np.isnan(mm):
                                continue
                            if any(int(fx.get("charge", 1)) == 2 for fx in flist) and any(float(fx["canonical_mz"]) > 1.5 * mm for fx in flist):
                                continue
                            test_res = [(fx, resolve_best_adduct(mm, float(fx["canonical_mz"]), fx["polarity"], fx.get("adduct", ""), tol_ppm=10.0)) for fx in flist]
                            if all(r is not None for _, r in test_res):
                                old_f = c["formula"]
                                c["formula"] = mf
                                c["structural_name"] = ""
                                c["annotation_source"] = "Tier3_msbuddy_v2.1.2"
                                c["annotation_level"] = "Tier3_msbuddy_Level4"
                                c["annotation_rationale"] = (
                                    f"msbuddy 2.1.2 fallback formula={mf} (FDR={float(mfdr):.4f}; resolved all {len(flist)} compound adducts <=10 ppm, replacing {old_f})"
                                )
                                for fx, (new_ad, new_z, _) in test_res:
                                    fx["adduct"] = new_ad
                                    fx["charge"] = int(new_z)
                                    fx["annotation_source"] = "Tier3_msbuddy_v2.1.2"
                                    fx["annotation_rationale"] = c["annotation_rationale"]
                                    n_adducts_resolved += 1
                                n_formulas_recovered_msb += 1
                                msb_recovered = True
                                break
                    if msb_recovered:
                        pass
                    elif n_ok == 0 or (c["schymanski_level"] == "Level_4" and n_ok < len(flist)):
                        old_f = c["formula"]
                        c["annotation_rationale"] = (clean_str(c.get("annotation_rationale", "")) + f" [Formula {old_f} cleared: contradicts co-eluting compound adduct(s) >10 ppm]").strip()
                        c["formula"] = ""
                        c["smiles"] = ""
                        c["inchikey"] = ""
                        n_formulas_cleared_mismatch += 1
                    else:
                        for f, res in res_list:
                            if res is not None:
                                new_ad, new_z, _ = res
                                if f["adduct"] != new_ad or int(f["charge"]) != int(new_z):
                                    f["adduct"] = new_ad
                                    f["charge"] = int(new_z)
                                    n_adducts_resolved += 1
                            else:
                                gen_ad = "[M+?]+" if f["polarity"] == "Pos" else "[M-?]-"
                                if f["adduct"] != gen_ad:
                                    f["adduct"] = gen_ad
                                    n_sib_set_generic += 1

        # STRICT SCHYMANSKI INVARIANT: Any Level_4 compound with empty formula MUST downgrade to Level_5!
        # (Schymanski Level 4 = "Unequivocal Molecular Formula"; clear bogus CANOPUS class / stale triage name!)
        if c["schymanski_level"] == "Level_4" and not clean_str(c.get("formula", "")):
            c["schymanski_level"] = "Level_5"
            c["annotation_source"] = "Unannotated"
            c["annotation_level"] = "Unannotated"
            c["structural_name"] = ""
            c["chemical_class"] = "Unannotated"
            for f in flist:
                f["schymanski_level"] = "Level_5"
                f["annotation_source"] = "Unannotated"
            n_l4_downgraded_l5 += 1

        # Hard invariant: 0 compounds at Level_1 / Level_2a / Level_2b / Level_4 may have empty formula!
        if c["schymanski_level"] in ("Level_1", "Level_2a", "Level_2b", "Level_4"):
            assert clean_str(c.get("formula", "")), (
                f"SCHYMANSKI VIOLATION on {cid}: {c['schymanski_level']} has empty formula!"
            )

        # Strict action precedence: WARN > EXOG > SOLV > UNANN
        all_acts = [c["recommended_action"]] + [f["recommended_action"] for f in flist]
        if c["is_endogenous_lipid_mimic"]:
            all_acts.append("WARN_QUANT_INTERFERENCE")
        if c["solvent_overlap_flag"]:
            all_acts.append("EXCLUDE_SOLVENT_BACKGROUND")
        best_act = max(all_acts, key=lambda a: ACTION_PRECEDENCE[a])

        # HARD POLICY A2 CHECK ON COMPOUND LEVEL:
        # Any newly promoted EXCLUDE_CONFIRMED_EXOGENOUS compound (not already EXOG in v0.2.0) MUST be Level_1 or Level_2a!
        if best_act == "EXCLUDE_CONFIRMED_EXOGENOUS" and cid not in v020_exog_cmp_ids:
            if c["schymanski_level"] not in ("Level_1", "Level_2a"):
                raise AssertionError(
                    f"POLICY A2 VIOLATION on compound {cid}: newly promoted EXOG has schymanski_level={c['schymanski_level']}!"
                )

        c["recommended_action"] = best_act
        c["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[best_act]
        for f in flist:
            f["recommended_action"] = best_act
            f["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[best_act]
            f["is_endogenous_lipid_mimic"] = 1 if (best_act == "WARN_QUANT_INTERFERENCE") else 0

    print(
        f"Stage 5 Adduct/Formula Audit: resolved_adducts={n_adducts_resolved}, "
        f"msb_fallback_recovered={n_formulas_recovered_msb}, cleared_mismatched_formulas={n_formulas_cleared_mismatch}, "
        f"l4_empty_downgraded_l5={n_l4_downgraded_l5}, unmatched_siblings_marked_generic={n_sib_set_generic}",
        flush=True,
    )

    # Strict Homologue Monotonicity Filter (v0.2.0 invariant: >=3 members & strictly monotonic RT by rep_mz!)
    hom_groups = defaultdict(list)
    for cid in active_cids:
        hid = clean_str(comp_records[cid].get("homologue_series_id", ""))
        if hid:
            hom_groups[hid].append(cid)
    n_hom_kept = 0
    n_hom_demoted_to_note = 0
    for hid, cids_g in hom_groups.items():
        cids_sorted = sorted(cids_g, key=lambda x: float(comp_records[x]["rep_mz"]))
        rts_g = np.array([float(comp_records[x]["canonical_rt_dionex_min"]) for x in cids_sorted], dtype=float)
        mzs_g = np.array([float(comp_records[x]["rep_mz"]) for x in cids_sorted], dtype=float)
        is_kmd = hid.startswith("KMD_")
        ok_chain = (
            len(cids_sorted) >= 3
            and not np.any(np.diff(rts_g) < 0)
            and ((not is_kmd) or (not np.any(np.diff(mzs_g) < 1.0)))
        )
        if ok_chain:
            n_hom_kept += 1
        else:
            n_hom_demoted_to_note += 1
            for cid_x in cids_sorted:
                cx = comp_records[cid_x]
                step_x = clean_str(cx.get("homologue_step_name", ""))
                note_tok = f"[KMD_cluster={hid}({step_x})]" if step_x else f"[KMD_cluster={hid}]"
                if note_tok not in clean_str(cx.get("annotation_rationale", "")):
                    cx["annotation_rationale"] = (clean_str(cx.get("annotation_rationale", "")) + " " + note_tok).strip()
                cx["homologue_series_id"] = ""
                cx["homologue_step_name"] = ""
    print(f"Stage 5 Homologue Monotonicity Filter: kept_strict_chains={n_hom_kept}, moved_to_rationale={n_hom_demoted_to_note}", flush=True)

    # Propagate final recommended_action onto spectra
    spec_df["recommended_action"] = [feat_records[fid]["recommended_action"] for fid in spec_df["feature_id"]]

    # Load Table 8: level1_authentic_standards (414 clean multi-CE authentic standard spectra)
    l1_std_pq = L1_DIR / "level1_authentic_standards_spectra.parquet"
    l1_std_df = pd.read_parquet(l1_std_pq).reset_index(drop=True)
    for col in ("chemical_name", "chemical_class", "formula", "smiles", "inchikey", "structure_ambiguity_note", "adduct", "isotope_tag"):
        if col in l1_std_df.columns:
            l1_std_df[col] = l1_std_df[col].fillna("").astype(str)

    # Assemble clean ordered DataFrames (8 tables)
    comp_cols = [
        "compound_id", "paper_ids", "in_original_paper", "paper_containers",
        "containers_list", "n_containers", "is_cross_container",
        "polarities", "n_ion_features", "rep_mz", "canonical_rt_dionex_min",
        "structural_name", "formula", "smiles", "inchikey", "chemical_class",
        "annotation_level", "schymanski_level", "annotation_source",
        "sirius_canopus_class", "elution_profile", "annotation_rationale",
        "keller2008_putative_note",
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
        "schymanski_level", "annotation_source", "sirius_canopus_class",
        "elution_profile", "annotation_rationale",
        "confidence_tier", "n_spectra_total", "n_spectra_AHigh", "best_ms2_tier",
        "ms2_conflict_flag", "quality_grade", "library_role",
        "n_spectra_core_AHigh", "n_spectra_extended", "candidate_substatus",
    ]
    spec_cols = list(spec_df.columns)
    fce_cols = list(fce_df.columns)

    comp_df_out = pd.DataFrame([comp_records[cid] for cid in active_cids])[comp_cols].reset_index(drop=True)
    feat_df_out = pd.DataFrame(list(feat_records.values()))[feat_cols].reset_index(drop=True)
    spec_df_out = spec_df[spec_cols].reset_index(drop=True)
    quar_df_out = quar_df.reset_index(drop=True)
    fce_df_out = pd.DataFrame(list(fce_map.values()))[fce_cols].sort_values(["feature_id", "container"]).reset_index(drop=True)

    primary_df_out = feat_df_out[feat_df_out["quality_grade"].isin(["A", "B", "C"])].copy().reset_index(drop=True)
    cand_df_out = feat_df_out[feat_df_out["quality_grade"] == "D"].copy().reset_index(drop=True)
    assert len(primary_df_out) + len(cand_df_out) == len(feat_df_out)

    print(f"Final v0.3.0 counts: compounds={len(comp_df_out)}, features={len(feat_df_out)} (Primary={len(primary_df_out)}, Cand={len(cand_df_out)}), spectra={len(spec_df_out)}, quar={len(quar_df_out)}, fce={len(fce_df_out)}, l1_std={len(l1_std_df)}", flush=True)
    print(f"Schymanski (compounds):     {comp_df_out['schymanski_level'].value_counts().to_dict()}", flush=True)
    print(f"Schymanski (primary MS2):   {primary_df_out['schymanski_level'].value_counts().to_dict()}", flush=True)
    print(f"Actions (compounds):        {comp_df_out['recommended_action'].value_counts().to_dict()}", flush=True)
    print(f"Actions (features):         {feat_df_out['recommended_action'].value_counts().to_dict()}", flush=True)
    print(f"Elution profile (features): {feat_df_out['elution_profile'].value_counts().to_dict()}", flush=True)

    # Export 8 tables (Parquet + CSV + SQLite)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    LIBS_DIR.mkdir(parents=True, exist_ok=True)
    tables = [
        ("compounds", comp_df_out),
        ("features", feat_df_out),
        ("primary_ms2_features", primary_df_out),
        ("ms1_candidate_pool", cand_df_out),
        ("spectra", spec_df_out),
        ("quarantine_artifacts", quar_df_out),
        ("feature_container_evidence", fce_df_out),
        ("level1_authentic_standards", l1_std_df),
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
            schymanski_level TEXT NOT NULL,
            annotation_source TEXT,
            sirius_canopus_class TEXT,
            elution_profile TEXT NOT NULL,
            annotation_rationale TEXT,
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
            schymanski_level TEXT NOT NULL,
            annotation_source TEXT,
            sirius_canopus_class TEXT,
            elution_profile TEXT NOT NULL,
            annotation_rationale TEXT,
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
            schymanski_level TEXT NOT NULL,
            annotation_source TEXT,
            sirius_canopus_class TEXT,
            elution_profile TEXT NOT NULL,
            annotation_rationale TEXT,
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
            schymanski_level TEXT NOT NULL,
            annotation_source TEXT,
            sirius_canopus_class TEXT,
            elution_profile TEXT NOT NULL,
            annotation_rationale TEXT,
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
        CREATE TABLE level1_authentic_standards (
            std_spectrum_id TEXT PRIMARY KEY,
            platform TEXT NOT NULL,
            analyzer_type TEXT NOT NULL,
            acq_mode TEXT NOT NULL,
            source_file TEXT NOT NULL,
            std_token TEXT,
            polarity TEXT NOT NULL,
            collision_energy TEXT NOT NULL,
            rep_token TEXT,
            is_redo INTEGER,
            series_id TEXT NOT NULL,
            oligomer_n INTEGER,
            chemical_name TEXT NOT NULL,
            chemical_class TEXT NOT NULL,
            formula TEXT,
            exact_neutral_mass REAL,
            smiles TEXT,
            inchikey TEXT,
            rdkit_validated INTEGER,
            rdkit_mass_err_mda REAL,
            structure_ambiguity_note TEXT,
            adduct TEXT NOT NULL,
            charge INTEGER NOT NULL,
            isotope_tag TEXT NOT NULL,
            theo_m0_mz REAL,
            theo_prec_mz REAL NOT NULL,
            obs_prec_mz REAL NOT NULL,
            prec_offset_ppm REAL,
            sched_rt_min REAL,
            obs_rt_min REAL,
            dionex_rt_min REAL NOT NULL,
            rt_cal_source TEXT,
            n_raw_scans INTEGER,
            n_nonempty_scans INTEGER,
            n_sel_scans INTEGER,
            max_ms1_int REAL,
            max_ms2_bp REAL,
            precursor_purity REAL,
            ms2_snr REAL,
            n_peaks INTEGER,
            n_non_prec_gt5pct INTEGER,
            precursor_iso_frac REAL,
            quality_tier TEXT NOT NULL,
            peaks_json TEXT NOT NULL
        );
        CREATE TABLE library_metadata (
            key TEXT PRIMARY KEY,
            value TEXT
        );
        CREATE INDEX idx_features_mz_rt ON features(polarity, canonical_mz, canonical_rt_dionex_min);
        CREATE INDEX idx_features_grade_act ON features(quality_grade, library_role, recommended_action);
        CREATE INDEX idx_features_schy_bleed ON features(schymanski_level, elution_profile);
        CREATE INDEX idx_spectra_feat ON spectra(feature_id, quality_tier);
        CREATE INDEX idx_fce_container ON feature_container_evidence(container, has_ms2);
        CREATE INDEX idx_l1std_series ON level1_authentic_standards(series_id, collision_energy, theo_prec_mz);
        """
    )
    for name, df in tables:
        df.to_sql(name, conn, if_exists="append", index=False)

    meta_kv = [
        ("version", VERSION),
        ("baseline_version", BASELINE_VERSION),
        ("baseline_git_commit", BASELINE_COMMIT),
        ("build_mode", "4tier_chemical_annotation_plus_level1_authentic_standards"),
        ("containers", "Eppendorf;Fisher;Axygen;Corning"),
        ("policy_a2", "Strict Schymanski Level_1/Level_2a only for new EXCLUDE_CONFIRMED_EXOGENOUS promotions; Level_2b/3/4/5 synthetic leachables remain EXCLUDE_UNANNOTATED_LEACHABLE"),
        ("policy_a3", "Conservative same-container Fisher/Axygen co-elution adduct grouping (<=0.10m, <=5ppm, 0 legacy LCAT_E_CMP_* merges)"),
        ("policy_a4", "Explicit elution_profile (continuous_bleed vs chromatographic_peak) preserving 100% of v0.2.0 feature_ids"),
        ("nist_redistribution_policy", "ZERO NIST spectra redistributed in ref_db/; GNPS_NIST14_READONLY appears only as read-only annotation provenance metadata"),
        ("build_timestamp_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
        ("n_compounds", str(len(comp_df_out))),
        ("n_features", str(len(feat_df_out))),
        ("n_primary_ms2_features", str(len(primary_df_out))),
        ("n_ms1_candidate_pool", str(len(cand_df_out))),
        ("n_spectra", str(len(spec_df_out))),
        ("n_quarantine", str(len(quar_df_out))),
        ("n_feature_container_evidence", str(len(fce_df_out))),
        ("n_level1_authentic_standards", str(len(l1_std_df))),
    ]
    conn.executemany("INSERT INTO library_metadata(key, value) VALUES (?, ?)", meta_kv)
    conn.commit()
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    conn.close()
    assert len(fk_err) == 0, f"SQLite FK violations: {fk_err[:5]}"
    print("SQLite written (8 tables) & PRAGMA foreign_key_check = 0 violations!", flush=True)

    # Export MSP & MGF (Pos/Neg Core + Extended + Quarantine + Level1_Authentic_Standards)
    feat_map = feat_df_out.set_index("feature_id").to_dict("index")
    comp_map = comp_df_out.set_index("compound_id").to_dict("index")
    lib_counts = {}
    for pol, pol_full in [("Pos", "Positive"), ("Neg", "Negative")]:
        pspec = spec_df_out[spec_df_out["polarity"] == pol]
        core = pspec[(pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"].astype(bool))]
        ext = pspec[pspec["quality_tier"].isin(EXTENDED_TIERS)]

        n_core = write_standard_msp_and_mgf_v030(
            core, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.mgf",
            pol_full,
        )
        n_ext = write_standard_msp_and_mgf_v030(
            ext, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.mgf",
            pol_full,
        )
        lib_counts[f"{pol}_Core_AHigh"] = n_core
        lib_counts[f"{pol}_Extended"] = n_ext
        print(f"  Exported {pol}: Core_AHigh={n_core}, Extended={n_ext} (MSP+MGF)", flush=True)

    qmsp_v030 = qmsp_v020_txt.replace(f"VERSION={BASELINE_VERSION}", f"VERSION={VERSION}")
    (LIBS_DIR / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp").write_text(qmsp_v030, encoding="utf-8", newline="\n")
    lib_counts["Quarantine_RingingArtifacts_MSP"] = qmsp_v030.count("NAME:")

    n_l1_exp = write_level1_standards_msp_and_mgf(
        l1_std_df,
        LIBS_DIR / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.msp",
        LIBS_DIR / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.mgf",
    )
    lib_counts["Level1_Authentic_Standards"] = n_l1_exp
    print(f"  Exported Supplementary Level1_Authentic_Standards: {n_l1_exp} (MSP+MGF)", flush=True)

    # Remove obsolete v0.2.0 artifacts in ref_db/ (v0.2.0 is archived in Git commit 908ccff)
    removed_v020 = []
    if not args.keep_v020_files:
        for old_p in [
            REF_DB_ROOT / "lipid_cat_v0.2.0.sqlite",
            REF_DB_ROOT / "build_summary_v0.2.0.json",
            *sorted(LIBS_DIR.glob("LipidCAT_v0.2.0_*")),
        ]:
            if old_p.exists():
                old_p.unlink()
                removed_v020.append(str(old_p.relative_to(REPO_ROOT)))
        print(f"  Cleaned obsolete v0.2.0 ref_db artifacts: {len(removed_v020)} files", flush=True)

    # Write build_summary_v0.3.0.json
    core_mask = (spec_df_out["quality_tier"] == "A_High") & (~spec_df_out["ms2_conflict_flag"].astype(bool))
    summary = {
        "version": VERSION,
        "baseline_version": BASELINE_VERSION,
        "baseline_git_commit": BASELINE_COMMIT,
        "counts": {
            "compounds": int(len(comp_df_out)),
            "features": int(len(feat_df_out)),
            "features_pos": int((feat_df_out["polarity"] == "Pos").sum()),
            "features_neg": int((feat_df_out["polarity"] == "Neg").sum()),
            "primary_ms2_features": int(len(primary_df_out)),
            "ms1_candidate_pool": int(len(cand_df_out)),
            "spectra": int(len(spec_df_out)),
            "quarantine_artifacts": int(len(quar_df_out)),
            "feature_container_evidence": int(len(fce_df_out)),
            "level1_authentic_standards": int(len(l1_std_df)),
        },
        "schymanski_compounds": comp_df_out["schymanski_level"].value_counts().to_dict(),
        "schymanski_features": feat_df_out["schymanski_level"].value_counts().to_dict(),
        "schymanski_primary_ms2": primary_df_out["schymanski_level"].value_counts().to_dict(),
        "quality_grades_features": feat_df_out["quality_grade"].value_counts().sort_index().to_dict(),
        "quality_grades_compounds": comp_df_out["quality_grade"].value_counts().sort_index().to_dict(),
        "actions_compounds": comp_df_out["recommended_action"].value_counts().to_dict(),
        "actions_features": feat_df_out["recommended_action"].value_counts().to_dict(),
        "actions_spectra": spec_df_out["recommended_action"].value_counts().to_dict(),
        "elution_profile_features": feat_df_out["elution_profile"].value_counts().to_dict(),
        "elution_profile_primary_ms2": primary_df_out["elution_profile"].value_counts().to_dict(),
        "sirius_canopus_annotated_features": int((feat_df_out["sirius_canopus_class"] != "").sum()),
        "sirius_canopus_annotated_primary_ms2": int((primary_df_out["sirius_canopus_class"] != "").sum()),
        "spectra_tiers": spec_df_out["quality_tier"].value_counts().to_dict(),
        "prestage_fixes": {
            "split_features": n_split_feats,
            "same_inst_drt_demoted": n_drt_demoted,
            "bp59_fmd_212_demoted": n_bp59_demoted,
            "bp_is_fmd_demoted": n_bpfmd_demoted,
        },
        "policy_a3_adduct_grouping": {
            "groups_applied": n_adg_applied,
            "features_regrouped": n_feats_regrouped,
        },
        "annotation_tier_stats": {
            "level1_strict_matches": n_l1_strict,
            "level2b_std_ms1rt_pdms": n_l1_ms1rt_l2b,
            "disproved_paper_fids": disproved_paper_fids,
            "tier2_exog_L1_L2a": n_t2_exog,
            "tier2_solv_L2a": n_t2_solv_l2a,
            "tier2_warn_endo": n_t2_warn,
            "tier2_informative_L2b_L3_L4": n_t2_l2b3,
            "continuous_eluter_slices_propagated": n_ce_propagated,
            "manual_hubs_1_50_solved_members": n_hub_feat_applied,
            "manual_hubs_1_50_family_fill": n_hub_fam_applied,
            "manual_hubs_1_50_applied": n_hub_feat_applied + n_hub_fam_applied,
            "kmd_chains_propagated": n_kmd_prop,
            "custom_si_L3": n_si_l3,
            "sirius_L3_L4": n_sirius_l34,
            "msbuddy_L4": n_msb_l4,
            "new_exog_promotions_count": len(new_exog_promotions),
            "new_warn_promotions_count": len(new_warn_promotions),
        },
        "library_exports": lib_counts,
        "removed_v020_artifacts": removed_v020,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(REF_DB_ROOT / f"build_summary_{VERSION}.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\nLipidCAT {VERSION} build finished cleanly in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
