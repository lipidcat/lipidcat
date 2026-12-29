#!/usr/bin/env python3
"""
Build Lipid CAT Multi-Container Reference Database v0.3.1 (Option 1 Corning Glass Curation Patch).

Deterministically builds v0.3.1 atop the frozen v0.3.0 (Git 13fc4d5) empirical baseline,
applying all 7 surgical Option 1 Corning Glass curation fixes verified in the full 55-feature audit:
  1. Demote the 5 noise-corrupted / chimeric Corning B3 spectra to C_LowSignal (in parity with
     refreshed corning_2023_cleaned_ms2.parquet: 20 -> 15 spotless Corning B3 spectra in Extended,
     0 in Core_AHigh):
       - LCAT_MC_SPEC_00006 (LCAT_MC_POS_0001, G0003 TG 50:0 CID60: 100% electronic noise / FMD)
       - LCAT_MC_SPEC_00008 (LCAT_MC_POS_0003, G0007 CID20: chimeric 204.1603)
       - LCAT_MC_SPEC_00014 (LCAT_E_POS_0637,  G0009 TG 54:0 CID60: noise-dominated cos85=0.189 conflict)
       - LCAT_MC_SPEC_00023 (LCAT_MC_POS_0006, G0012 CID60: 100% noise / FMD 66.292 & 168.723)
       - LCAT_MC_SPEC_00036 (LCAT_MC_POS_0012, G0021 CID20: impossible-MD noise 421.768)
     Cleanly recomputes feature/compound quality_grade, library_role, candidate_substatus,
     is_primary_representative, and feature_container_evidence (has_ms2 / best_ms2_grade_in_container).
  2. Decouple G0026/G0011 (C31H62O Palmitone) from Fisher's isobaric C31H65NO oxy-alkylamine
     (LCAT_MC_POS_0018, 62.0600 ethanolamine MS2):
       - LCAT_MC_POS_0018 remains strictly Fisher-only (Grade A, LCAT_MC_CMP_0004, C31H65NO, continuous_bleed).
       - New decoupled Corning feature LCAT_MC_POS_0018_CORN (G0026, 468.51430 [M+NH4]+) is grouped with
         LCAT_MC_POS_0005 (G0011, 451.48760 [M+H]+) in new compound LCAT_MC_CMP_0004_CORN (C31H62O Palmitone,
         Grade D, Level_3, EXCLUDE_UNANNOTATED_LEACHABLE per strict Policy A2).
       - Preserves 100% of v0.3.0 feature_ids (11,976 + 1 = 11,977) and 100% of v0.1.3 LCAT_E_CMP_* IDs (1,048).
  3. Protect G0043 (LCAT_MC_POS_0029) & G0045 (LCAT_MC_POS_0030) as WARN_QUANT_INTERFERENCE:
       - TG 52:0 (C55H106O6) amine adducts ([M+TEA+H]+ -1.62 ppm & [M+C5H13N+H]+ +0.61 ppm @ 22.48 min),
         Level_2b, is_endogenous_lipid_mimic=1, CONFIRMED_ENDOGENOUS_MIMIC.
  4. Curate newly elucidated Corning chemical families (strictly honoring Policy A2 -> EXCLUDE_UNANNOTATED_LEACHABLE):
       - C31/C33/C35 Dialkyl Ketone Triad (strictly RT-monotonic +C2H4 homologue chain KMD_C2H4_POS_220,
         19.04 -> 19.88 -> 20.59 min; all adducts <3.2 ppm):
           * LCAT_MC_CMP_0004_CORN: Palmitone (C31H62O, Level_3)
           * LCAT_MC_CMP_0003:      Di-n-hexadecyl ketone (C33H66O, Level_2b; clean B3 -NH3 -> 479.5180 on G0015)
           * LCAT_MC_CMP_0009:      Stearone (C35H70O, Level_3)
       - Glycol Dibenzoate Plasticizers (all adducts <4.2 ppm):
           * LCAT_MC_CMP_0012 (G0033/G0025): Diethylene glycol dibenzoate (DEGDB, C18H18O5, Level_3)
           * LCAT_MC_CMP_0014 (G0030) & LCAT_E_CMP_0282 (G0004/G0005): Dipropylene glycol dibenzoate (DPGDB, C20H22O5, Level_3)
       - G0013 (LCAT_MC_POS_0007 / LCAT_MC_CMP_0005): retained Level_5 UNANN with explicit Canez & Li (2024)
         Table S12 +10 mDa digit typo rationale (317.1262 vs MSMS_Plan.xlsx 317.1162 = DBP [M+K]+ +3.9 ppm).
  5. Re-anchor canonical_mz of the 5 remaining shared Corning-seeded features (LCAT_MC_POS_0001/0008/0010/0011/0020)
     plus decoupled Fisher LCAT_MC_POS_0018 onto lock-mass-calibrated Fisher/Axygen Orbitrap coordinates, syncing
     spectra.precursor_mz, spectra.prec_offset_ppm, and compounds.rep_mz.

Protected directories (NEVER modified):
  raw_data/, literature/, target_lists/, processed_data/others/, admin/map_filename_renames.tsv
Files owned by data-audit (NEVER modified here):
  ref_db/audit/, ref_db/README.md, ref_db/CHANGELOG.md, pipeline/README.md, pipeline/audit/, admin/
"""

import argparse
import json
import math
import re
import shutil
import sqlite3
import subprocess
import time
from collections import defaultdict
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

VERSION = "v0.3.1"
BASELINE_VERSION = "v0.3.0"
BASELINE_COMMIT = "13fc4d5"
SQLITE_PATH = REF_DB_ROOT / f"lipid_cat_{VERSION}.sqlite"

ANNO_DIR = REPO_ROOT / "processed_data" / "exploration" / "05_v030_annotation"
V030_CACHE_DIR = ANNO_DIR / "v030_frozen_snapshot"
V020_CACHE_DIR = ANNO_DIR / "v020_frozen_snapshot"
CORN_MS2_PQ = REPO_ROOT / "processed_data" / "exploration" / "04_v020_multicontainer" / "corning_glass" / "corning_2023_cleaned_ms2.parquet"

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
BAD_STRS = {"", "nan", "none", "null", "na", "n/a"}
FORMULA_RE = re.compile(r"^([A-Z][a-z]?\d*)+[+-]?$")

ATOM_MASS = {
    "H": 1.00782503223, "B": 11.00930536, "C": 12.0, "N": 14.00307400443, "O": 15.99491461957,
    "F": 18.99840316273, "Na": 22.9897692820, "Mg": 23.9850417, "Si": 27.97692653465,
    "P": 30.97376199842, "S": 31.9720711744, "Cl": 34.968852682,
    "K": 38.9637064864, "Ca": 39.96259086, "Br": 78.9183376, "I": 126.9044719, "D": 2.01410177812,
    "e": 0.000548579909,
}

ADDUCT_SPEC_MAP = {
    "[M+H]+": (1, ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    "[M+NH4]+": (1, ATOM_MASS["N"] + 4 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    "[M+Na]+": (1, ATOM_MASS["Na"] - ATOM_MASS["e"], 1),
    "[M+K]+": (1, ATOM_MASS["K"] - ATOM_MASS["e"], 1),
    "[M+ACN+NH4]+": (1, 2 * ATOM_MASS["C"] + 7 * ATOM_MASS["H"] + 2 * ATOM_MASS["N"] - ATOM_MASS["e"], 1),
    "[M+TEA+H]+": (1, 6 * ATOM_MASS["C"] + 16 * ATOM_MASS["H"] + ATOM_MASS["N"] - ATOM_MASS["e"], 1),
    "[M+C5H13N+H]+": (1, 5 * ATOM_MASS["C"] + 14 * ATOM_MASS["H"] + ATOM_MASS["N"] - ATOM_MASS["e"], 1),
}

# Exact 5 noise-corrupted / chimeric Corning B3 spectra demoted to C_LowSignal in v0.3.1
CORNING_DEMOTE_SPEC_IDS = {
    "LCAT_MC_SPEC_00006",  # G0003 (LCAT_MC_POS_0001) CID60: 100% electronic noise / FMD, 0 TG DAGs
    "LCAT_MC_SPEC_00008",  # G0007 (LCAT_MC_POS_0003) CID20: chimeric 204.1603
    "LCAT_MC_SPEC_00014",  # G0009 (LCAT_E_POS_0637)  CID60: noise-dominated cos85=0.189 conflict vs Eppendorf A_High
    "LCAT_MC_SPEC_00023",  # G0012 (LCAT_MC_POS_0006) CID60: 100% noise / FMD (66.292, 168.723)
    "LCAT_MC_SPEC_00036",  # G0021 (LCAT_MC_POS_0012) CID20: impossible-MD noise (421.768)
}

# Independent Fisher/Axygen Orbitrap canonical_mz re-anchors for Corning-seeded shared features + decoupled Fisher 0018
ORBITRAP_REANCHOR_MZ = {
    "LCAT_MC_POS_0001": (852.80006, "Exploris240_Fisher"),    # TG 50:0 [M+NH4]+ (-1.65 ppm vs theory)
    "LCAT_MC_POS_0008": (449.33734, "Exploris240_Axygen"),    # Axygen;Corning
    "LCAT_MC_POS_0010": (273.18497, "Exploris240_FisherAxy"), # Galaxolidone (+0.20 ppm vs C18H24O2 [M+H]+)
    "LCAT_MC_POS_0011": (379.28212, "Exploris240_Axygen"),    # Axygen;Corning
    "LCAT_MC_POS_0018": (468.51387, "Exploris240_Fisher"),    # Decoupled Fisher C31H65NO (-0.04 ppm vs theory)
    "LCAT_MC_POS_0020": (163.07570, "QEHF_Fisher"),           # Fisher;Corning (+2.08 ppm vs C10H11O2+)
}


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


def verify_curated_adduct_ppm(formula, adduct, obs_mz, max_ppm=5.0):
    nm = calc_formula_exact_mass(formula)
    mult, delta, z = ADDUCT_SPEC_MAP[adduct]
    theo = (mult * nm + delta) / z
    ppm = (obs_mz - theo) / theo * 1e6
    assert abs(ppm) <= max_ppm, f"Curated adduct mass error >{max_ppm} ppm: {formula} {adduct} obs={obs_mz:.5f} theo={theo:.5f} ({ppm:+.2f} ppm)"
    return round(ppm, 2)


def ensure_v030_frozen_snapshot():
    """Ensure immutable v0.3.0 (13fc4d5) SQLite + Quarantine MSP exist in gitignored snapshot cache."""
    V030_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    snap_sql = V030_CACHE_DIR / "lipid_cat_v0.3.0.sqlite"
    snap_qmsp = V030_CACHE_DIR / "LipidCAT_v0.3.0_Quarantine_RingingArtifacts.msp"

    src_sql = REF_DB_ROOT / "lipid_cat_v0.3.0.sqlite"
    src_qmsp = LIBS_DIR / "LipidCAT_v0.3.0_Quarantine_RingingArtifacts.msp"

    if not snap_sql.exists():
        if src_sql.exists():
            shutil.copy2(src_sql, snap_sql)
            print(f"Cached frozen v0.3.0 SQLite snapshot -> {snap_sql}", flush=True)
        else:
            print(f"Restoring frozen v0.3.0 SQLite from git {BASELINE_COMMIT}...", flush=True)
            with open(snap_sql, "wb") as fh:
                subprocess.run(
                    ["git", "show", f"{BASELINE_COMMIT}:ref_db/lipid_cat_v0.3.0.sqlite"],
                    cwd=str(REPO_ROOT), stdout=fh, check=True,
                )
    if not snap_qmsp.exists():
        if src_qmsp.exists():
            shutil.copy2(src_qmsp, snap_qmsp)
        else:
            with open(snap_qmsp, "wb") as fh:
                subprocess.run(
                    ["git", "show", f"{BASELINE_COMMIT}:ref_db/libraries/LipidCAT_v0.3.0_Quarantine_RingingArtifacts.msp"],
                    cwd=str(REPO_ROOT), stdout=fh, check=True,
                )
    return snap_sql, snap_qmsp


def load_baseline_sqlite(snap_sql: Path):
    conn = sqlite3.connect(f"file:{snap_sql}?mode=ro", uri=True)
    comp_df = pd.read_sql_query("SELECT * FROM compounds", conn)
    feat_df = pd.read_sql_query("SELECT * FROM features", conn)
    spec_df = pd.read_sql_query("SELECT * FROM spectra", conn)
    quar_df = pd.read_sql_query("SELECT * FROM quarantine_artifacts", conn)
    fce_df = pd.read_sql_query("SELECT * FROM feature_container_evidence", conn)
    l1_df = pd.read_sql_query("SELECT * FROM level1_authentic_standards", conn)
    conn.close()
    return comp_df, feat_df, spec_df, quar_df, fce_df, l1_df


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
            f["best_ms2_tier"] = max((x[1]["quality_tier"] for x in slist), key=lambda t: TIER_RANK.get(t, -1))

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


def write_standard_msp_and_mgf(spec_df, feat_map, comp_map, msp_path, mgf_path, polarity):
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

            meta_kv = [(k, re.sub(r"[\r\n]+", " ", str(v)).replace(";", ",").replace("=", ":")) for k, v in meta_kv]
            comment_str = ";".join(f"{k}={v}" for k, v in meta_kv)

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


def main():
    parser = argparse.ArgumentParser(description="Build Lipid CAT Reference Database v0.3.1")
    parser.add_argument("--keep-v030-files", action="store_true", help="Do not delete obsolete v0.3.0 files in ref_db/")
    args = parser.parse_args()

    t0 = time.time()
    print(f"=== Building LipidCAT Multi-Container Reference Database {VERSION} (Corning Glass Curation Patch) ===", flush=True)

    # ------------------------------------------------------------------
    # STAGE 0: Load Frozen v0.3.0 (13fc4d5) Baseline & Verify Phase 1C Parity
    # ------------------------------------------------------------------
    snap_sql, snap_qmsp = ensure_v030_frozen_snapshot()
    comp_df, feat_df, spec_df, quar_df, fce_df, l1_std_df = load_baseline_sqlite(snap_sql)
    qmsp_v030_txt = snap_qmsp.read_text(encoding="utf-8")

    v030_feat_ids = set(feat_df["feature_id"])
    v030_exog_cmp_ids = set(comp_df.loc[comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "compound_id"])
    v013_e_cmp_ids = {c for c in comp_df["compound_id"] if str(c).startswith("LCAT_E_CMP_")}
    print(
        f"Loaded frozen v0.3.0 baseline: compounds={len(comp_df)}, features={len(feat_df)}, "
        f"spectra={len(spec_df)}, quar={len(quar_df)}, fce={len(fce_df)}, l1_std={len(l1_std_df)}",
        flush=True,
    )

    # Confirm refreshed Phase 1C corning_2023_cleaned_ms2.parquet has exactly 13 UBQ B3 + 49 C_LowSignal
    if CORN_MS2_PQ.exists():
        c62 = pd.read_parquet(CORN_MS2_PQ)
        n_c62_b3 = int((c62["quality_tier"] == "B3_UnverifiedPurity_2023CSV").sum())
        assert n_c62_b3 == 13, f"Expected 13 clean UBQ B3 in refreshed corning_2023_cleaned_ms2.parquet, got {n_c62_b3}"

    comp_records = {r["compound_id"]: dict(r) for _, r in comp_df.iterrows()}
    feat_records = {r["feature_id"]: dict(r) for _, r in feat_df.iterrows()}
    fce_map = {(r["feature_id"], r["container"]): dict(r) for _, r in fce_df.iterrows()}
    spec_df = spec_df.copy()

    # ------------------------------------------------------------------
    # STAGE 1: Demote the 5 Noise-Corrupted / Chimeric Corning B3 Spectra
    # ------------------------------------------------------------------
    demoted_mask = spec_df["spectrum_id"].isin(CORNING_DEMOTE_SPEC_IDS)
    assert int(demoted_mask.sum()) == 5, f"Expected 5 Corning spectra to demote, matched {int(demoted_mask.sum())}"
    demoted_fids = sorted(spec_df.loc[demoted_mask, "feature_id"].unique())
    spec_df.loc[demoted_mask, "quality_tier"] = "C_LowSignal"
    spec_df.loc[demoted_mask, "spec_quality"] = "LowSignal"
    spec_df.loc[demoted_mask, "is_primary_representative"] = 0

    # Sync feature_container_evidence (Corning has_ms2 & best_ms2_grade_in_container) on affected features
    for fid in demoted_fids:
        cor_b3_left = spec_df[
            (spec_df["feature_id"] == fid)
            & (spec_df["source_spectrum_id"].astype(str).str.startswith("CORN2023_"))
            & (spec_df["quality_tier"] != "C_LowSignal")
        ]
        if (fid, "Corning") in fce_map:
            if len(cor_b3_left) == 0:
                fce_map[(fid, "Corning")]["has_ms2"] = 0
                fce_map[(fid, "Corning")]["best_ms2_grade_in_container"] = "D"
            else:
                fce_map[(fid, "Corning")]["has_ms2"] = 1
                fce_map[(fid, "Corning")]["best_ms2_grade_in_container"] = "C"

    cor_b3_rem = spec_df[
        spec_df["source_spectrum_id"].astype(str).str.startswith("CORN2023_")
        & (spec_df["quality_tier"] == "B3_UnverifiedPurity_2023CSV")
    ]
    assert len(cor_b3_rem) == 15, f"Expected exactly 15 spotless Corning B3 spectra, got {len(cor_b3_rem)}"
    print(f"Stage 1 Demoted 5 junk/chimeric Corning B3 spectra -> {len(cor_b3_rem)} spotless Corning B3 remain ({cor_b3_rem['polarity'].value_counts().to_dict()})", flush=True)

    # ------------------------------------------------------------------
    # STAGE 2: Decouple G0026/G0011 (C31H62O Palmitone) from Fisher LCAT_MC_POS_0018 (C31H65NO)
    # ------------------------------------------------------------------
    assert "LCAT_MC_POS_0018" in feat_records and "LCAT_MC_POS_0005" in feat_records
    assert ("LCAT_MC_POS_0018", "Corning") in fce_map and ("LCAT_MC_POS_0018", "Fisher") in fce_map

    # 2A. Update LCAT_MC_POS_0018 to strictly Fisher-only (preserving ID, Grade A, C31H65NO, continuous_bleed)
    f18 = feat_records["LCAT_MC_POS_0018"]
    f18["containers_list"] = "Fisher"
    f18["n_containers"] = 1
    f18["is_cross_container"] = 0
    f18["in_original_paper"] = 0
    f18["paper_id"] = ""
    f18["paper_containers"] = ""
    f18["paper_mz"] = np.nan
    f18["rt_bruker_min"] = np.nan
    f18["platforms_list"] = "Thermo_QExactive_HF;Thermo_Exploris240"
    f18["n_platforms_detected"] = 2
    f18["source_origin"] = "Fisher_Orbitrap_C31H65NO_Decoupled_v031"
    f18["annotation_rationale"] = (
        clean_str(f18.get("annotation_rationale", ""))
        + " [v0.3.1: decoupled Corning G0026 (C31H62O Palmitone [M+NH4]+) into LCAT_MC_POS_0018_CORN; LCAT_MC_POS_0018 is Fisher-only C31H65NO oxy-alkylamine confirmed by 62.0600 ethanolamine MS2]"
    ).strip()
    spec_df.loc[spec_df["feature_id"] == "LCAT_MC_POS_0018", "containers_list"] = "Fisher"

    # Update LCAT_MC_CMP_0004 (Fisher-only C31H65NO) rationale
    c0004 = comp_records["LCAT_MC_CMP_0004"]
    c0004["annotation_rationale"] = (
        clean_str(c0004.get("annotation_rationale", ""))
        + " [v0.3.1: decoupled Corning G0011/G0026 (C31H62O Palmitone) into LCAT_MC_CMP_0004_CORN]"
    ).strip()

    # 2B. Create decoupled Corning feature LCAT_MC_POS_0018_CORN (G0026, 468.51430 [M+NH4]+)
    f05 = feat_records["LCAT_MC_POS_0005"]
    f18_corn = dict(f05)
    f18_corn.update({
        "feature_id": "LCAT_MC_POS_0018_CORN",
        "legacy_v013_feature_id": "",
        "compound_id": "LCAT_MC_CMP_0004_CORN",
        "polarity": "Pos",
        "source_origin": "Corning_2023_UBQ_Decoupled_G0026",
        "paper_id": "G0026",
        "in_original_paper": 1,
        "paper_containers": "Corning",
        "containers_list": "Corning",
        "n_containers": 1,
        "is_cross_container": 0,
        "known_adduct_parent_paper_id": "G0011",
        "canonical_mz": 468.51430,
        "paper_mz": 468.51430,
        "charge": 1,
        "adduct": "[M+NH4]+",
        "canonical_rt_dionex_min": 19.040,
        "rt_bruker_min": 19.040,
        "rt_qehf_min": np.nan,
        "rt_agilent_min": np.nan,
        "rt_agilent_source": "",
        "rt_exploris_min": np.nan,
        "rt_exploris_source": "",
        "n_platforms_detected": 1,
        "platforms_list": "Bruker_maXisII",
        "solvent_overlap_flag": 0,
        "solvent_overlap_source": "",
        "is_endogenous_lipid_mimic": 0,
        "endogenous_analogue_status": "UNANNOTATED_LEACHABLE",
        "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
        "schymanski_level": "Level_3",
        "annotation_source": "Corning_v031_ManualChemist",
        "sirius_canopus_class": "",
        "elution_profile": "chromatographic_peak",
        "n_spectra_total": 0,
        "n_spectra_AHigh": 0,
        "best_ms2_tier": "None",
        "ms2_conflict_flag": 0,
        "quality_grade": "D",
        "library_role": "CANDIDATE_MS1_POOL",
        "n_spectra_core_AHigh": 0,
        "n_spectra_extended": 0,
        "candidate_substatus": "MS1_Only",
    })
    feat_records["LCAT_MC_POS_0018_CORN"] = f18_corn

    # Move Corning FCE row from LCAT_MC_POS_0018 -> LCAT_MC_POS_0018_CORN
    cor_fce_18 = fce_map.pop(("LCAT_MC_POS_0018", "Corning"))
    cor_fce_18["feature_id"] = "LCAT_MC_POS_0018_CORN"
    cor_fce_18["has_ms2"] = 0
    cor_fce_18["best_ms2_grade_in_container"] = "D"
    fce_map[("LCAT_MC_POS_0018_CORN", "Corning")] = cor_fce_18

    # Move LCAT_MC_POS_0005 (G0011, 451.48760 [M+H]+) into LCAT_MC_CMP_0004_CORN
    f05["compound_id"] = "LCAT_MC_CMP_0004_CORN"
    f05["adduct"] = "[M+H]+"
    f05["charge"] = 1
    f05["sirius_canopus_class"] = ""
    f05["elution_profile"] = "chromatographic_peak"

    # Create compound LCAT_MC_CMP_0004_CORN (C31H62O Palmitone)
    c0004_corn = dict(comp_records["LCAT_MC_CMP_0003"])
    c0004_corn["compound_id"] = "LCAT_MC_CMP_0004_CORN"
    c0004_corn["keller2008_putative_note"] = ""
    c0004_corn["sirius_canopus_class"] = ""
    comp_records["LCAT_MC_CMP_0004_CORN"] = c0004_corn
    print("Stage 2 Decoupled G0026/G0011 -> LCAT_MC_POS_0018_CORN + LCAT_MC_POS_0005 in LCAT_MC_CMP_0004_CORN (Fisher LCAT_MC_POS_0018 preserved)", flush=True)

    # ------------------------------------------------------------------
    # STAGE 3 & 4: Curate G0043/G0045 (WARN), C31/C33/C35 Dialkyl Ketones, DEGDB/DPGDB & G0013 Note
    # ------------------------------------------------------------------
    def curate_compound(
        cid, *, formula, structural_name, chemical_class, schymanski_level,
        recommended_action, annotation_source, annotation_level, rationale,
        adduct_map, homologue_series_id=None, homologue_step_name=None,
        is_mimic=False, max_ppm=5.0,
    ):
        assert cid in comp_records, f"Missing compound {cid}"
        c = comp_records[cid]
        c["formula"] = formula
        c["smiles"] = ""
        c["inchikey"] = ""
        c["structural_name"] = structural_name
        c["chemical_class"] = chemical_class
        c["schymanski_level"] = schymanski_level
        c["annotation_source"] = annotation_source
        c["annotation_level"] = annotation_level
        c["annotation_rationale"] = rationale
        c["is_endogenous_lipid_mimic"] = 1 if is_mimic else 0
        c["recommended_action"] = recommended_action
        c["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[recommended_action]
        if homologue_series_id is not None:
            c["homologue_series_id"] = homologue_series_id
            c["homologue_step_name"] = homologue_step_name or ""

        for fid, add in adduct_map.items():
            f = feat_records[fid]
            assert f["compound_id"] == cid, f"Feature {fid} expected in {cid}, got {f['compound_id']}"
            ppm = verify_curated_adduct_ppm(formula, add, float(f["canonical_mz"]), max_ppm=max_ppm)
            f["adduct"] = add
            f["charge"] = 1
            f["schymanski_level"] = schymanski_level
            f["annotation_source"] = annotation_source
            f["annotation_rationale"] = rationale
            f["is_endogenous_lipid_mimic"] = 1 if is_mimic else 0
            f["recommended_action"] = recommended_action
            f["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[recommended_action]
            print(f"    Verified {cid} / {fid} ({f['paper_id']}): {formula} {add} mz={float(f['canonical_mz']):.5f} ({ppm:+.2f} ppm) -> {schymanski_level} / {recommended_action}", flush=True)

    # 3A. Protect G0043 & G0045 as TG 52:0 amine-adduct endogenous mimics (Level_2b, WARN_QUANT_INTERFERENCE)
    curate_compound(
        "LCAT_MC_CMP_0018",
        formula="C55H106O6",
        structural_name="TG 52:0 (16:0_18:0_18:0) [M+TEA+H]+ amine adduct",
        chemical_class="Triacylglycerol (endogenous lipid mimic)",
        schymanski_level="Level_2b",
        recommended_action="WARN_QUANT_INTERFERENCE",
        annotation_source="Corning_v031_ManualChemist",
        annotation_level="v0.3.1_Level_2b_ManualCurated",
        rationale="Corning G0043 (964.9251 @ 22.48 min) co-elutes with confirmed TG 52:0 G0002/G0010/G0022 (22.49 min) at exact +84.0939 Da (+0.0 mDa) = [M+TEA+H]+ (-1.62 ppm vs C55H106O6); isobaric with endogenous LMSD TG 58:0 -> WARN_QUANT_INTERFERENCE.",
        adduct_map={"LCAT_MC_POS_0029": "[M+TEA+H]+"},
        is_mimic=True,
        max_ppm=5.0,
    )
    curate_compound(
        "LCAT_MC_CMP_0019",
        formula="C55H106O6",
        structural_name="TG 52:0 (16:0_18:0_18:0) [M+C5H13N+H]+ amine adduct",
        chemical_class="Triacylglycerol (endogenous lipid mimic)",
        schymanski_level="Level_2b",
        recommended_action="WARN_QUANT_INTERFERENCE",
        annotation_source="Corning_v031_ManualChemist",
        annotation_level="v0.3.1_Level_2b_ManualCurated",
        rationale="Corning G0045 (950.9116 @ 22.48 min) co-elutes with confirmed TG 52:0 G0002/G0010/G0022 (22.49 min) as exact [M+C5H13N+H]+ (+0.61 ppm vs C55H106O6); isobaric with endogenous LMSD TG 57:0 -> WARN_QUANT_INTERFERENCE.",
        adduct_map={"LCAT_MC_POS_0030": "[M+C5H13N+H]+"},
        is_mimic=True,
        max_ppm=5.0,
    )

    # 4A. C31/C33/C35 Dialkyl Ketone Triad (strictly RT-monotonic +C2H4 homologue series KMD_C2H4_POS_220; UNANN per strict Policy A2!)
    KETONE_HOM_ID = "KMD_C2H4_POS_220"
    KETONE_STEP = "C2H4(28.03130)"
    curate_compound(
        "LCAT_MC_CMP_0004_CORN",
        formula="C31H62O",
        structural_name="Palmitone (hentriacontan-16-one; C31H62O dialkyl ketone)",
        chemical_class="Dialkyl ketone polymer additive (PlastChem S119)",
        schymanski_level="Level_3",
        recommended_action="EXCLUDE_UNANNOTATED_LEACHABLE",
        annotation_source="Corning_v031_ManualChemist",
        annotation_level="v0.3.1_Level_3_ManualCurated",
        rationale="Corning PTFE-cap dialkyl ketone triad head (19.04 min): G0011 [M+H]+ (+1.77 ppm) & G0026 [M+NH4]+ (+2.03 ppm) matching C31H62O Palmitone (PlastChem S119), decoupled from Fisher C31H65NO oxy-alkylamine (LCAT_MC_POS_0018); strictly RT-monotonic +C2H4 series with C33H66O (19.88m) & C35H70O (20.59m). Policy A2 -> EXCLUDE_UNANNOTATED_LEACHABLE.",
        adduct_map={"LCAT_MC_POS_0005": "[M+H]+", "LCAT_MC_POS_0018_CORN": "[M+NH4]+"},
        homologue_series_id=KETONE_HOM_ID,
        homologue_step_name=KETONE_STEP,
        is_mimic=False,
        max_ppm=5.0,
    )
    curate_compound(
        "LCAT_MC_CMP_0003",
        formula="C33H66O",
        structural_name="Di-n-hexadecyl ketone (tritriacontan-17-one; C33H66O dialkyl ketone)",
        chemical_class="Dialkyl ketone polymer additive (PlastChem S119)",
        schymanski_level="Level_2b",
        recommended_action="EXCLUDE_UNANNOTATED_LEACHABLE",
        annotation_source="Corning_v031_ManualChemist",
        annotation_level="v0.3.1_Level_2b_ManualCurated",
        rationale="Corning dialkyl ketone triad middle homologue (19.88 min): G0008 [M+H]+ (+0.21 ppm), G0015 [M+NH4]+ (+0.91 ppm; clean B3 CID20 MS2 LCAT_MC_SPEC_00027 shows -NH3 -> 479.5180 [100%] + 13C 480.5227 [24%]), & G0012 [M+Na]+ (+0.50 ppm) matching C33H66O (PlastChem S119); strictly RT-monotonic +C2H4 series (19.04 -> 19.88 -> 20.59 min). Policy A2 -> EXCLUDE_UNANNOTATED_LEACHABLE.",
        adduct_map={"LCAT_MC_POS_0004": "[M+H]+", "LCAT_MC_POS_0009": "[M+NH4]+", "LCAT_MC_POS_0006": "[M+Na]+"},
        homologue_series_id=KETONE_HOM_ID,
        homologue_step_name=KETONE_STEP,
        is_mimic=False,
        max_ppm=5.0,
    )
    curate_compound(
        "LCAT_MC_CMP_0009",
        formula="C35H70O",
        structural_name="Stearone (pentatriacontan-18-one; C35H70O dialkyl ketone)",
        chemical_class="Dialkyl ketone polymer additive (PlastChem S119)",
        schymanski_level="Level_3",
        recommended_action="EXCLUDE_UNANNOTATED_LEACHABLE",
        annotation_source="Corning_v031_ManualChemist",
        annotation_level="v0.3.1_Level_3_ManualCurated",
        rationale="Corning dialkyl ketone triad tail homologue (20.59 min): G0021 [M+H]+ (+3.15 ppm), G0027 [M+NH4]+ (+2.19 ppm), & G0023 [M+Na]+ (+1.23 ppm) matching C35H70O Stearone (PlastChem S119); strictly RT-monotonic +C2H4 series (19.04 -> 19.88 -> 20.59 min). Policy A2 -> EXCLUDE_UNANNOTATED_LEACHABLE.",
        adduct_map={"LCAT_MC_POS_0012": "[M+H]+", "LCAT_MC_POS_0019": "[M+NH4]+", "LCAT_MC_POS_0014": "[M+Na]+"},
        homologue_series_id=KETONE_HOM_ID,
        homologue_step_name=KETONE_STEP,
        is_mimic=False,
        max_ppm=5.0,
    )

    # 4B. Glycol Dibenzoate Plasticizers (DEGDB & DPGDB; Level_3, UNANN per strict Policy A2!)
    curate_compound(
        "LCAT_MC_CMP_0012",
        formula="C18H18O5",
        structural_name="Diethylene glycol dibenzoate (DEGDB; C18H18O5 benzoate plasticizer)",
        chemical_class="Benzoate plasticizer (PlastChem S119)",
        schymanski_level="Level_3",
        recommended_action="EXCLUDE_UNANNOTATED_LEACHABLE",
        annotation_source="Corning_v031_ManualChemist",
        annotation_level="v0.3.1_Level_3_ManualCurated",
        rationale="Corning co-eluting benzoate plasticizer pair (2.00-2.01 min, dm=21.9819 Da): G0033 [M+H]+ (+4.13 ppm) & G0025 [M+Na]+ (+3.74 ppm) matching C18H18O5 Diethylene glycol dibenzoate (PlastChem S119). Policy A2 -> EXCLUDE_UNANNOTATED_LEACHABLE.",
        adduct_map={"LCAT_MC_POS_0023": "[M+H]+", "LCAT_MC_POS_0017": "[M+Na]+"},
        is_mimic=False,
        max_ppm=5.0,
    )
    curate_compound(
        "LCAT_MC_CMP_0014",
        formula="C20H22O5",
        structural_name="Dipropylene glycol dibenzoate (DPGDB; C20H22O5 benzoate plasticizer)",
        chemical_class="Benzoate plasticizer (PlastChem S119)",
        schymanski_level="Level_3",
        recommended_action="EXCLUDE_UNANNOTATED_LEACHABLE",
        annotation_source="Corning_v031_ManualChemist",
        annotation_level="v0.3.1_Level_3_ManualCurated",
        rationale="Corning G0030 (401.2084 @ 2.92 min) exact [M+ACN+NH4]+ (+3.24 ppm) of C20H22O5 Dipropylene glycol dibenzoate (PlastChem S119), co-eluting with shared PTFE-cap parent triad G0004 [M+H]+ / G0005 [M+Na]+ (LCAT_E_CMP_0282) & G0029 [C10H11O2]+ (2.92 min). Policy A2 -> EXCLUDE_UNANNOTATED_LEACHABLE.",
        adduct_map={"LCAT_MC_POS_0021": "[M+ACN+NH4]+"},
        is_mimic=False,
        max_ppm=5.0,
    )
    curate_compound(
        "LCAT_E_CMP_0282",
        formula="C20H22O5",
        structural_name="Dipropylene glycol dibenzoate (DPGDB; C20H22O5 benzoate plasticizer)",
        chemical_class="Benzoate plasticizer (PlastChem S119)",
        schymanski_level="Level_3",
        recommended_action="EXCLUDE_UNANNOTATED_LEACHABLE",
        annotation_source="Corning_v031_ManualChemist",
        annotation_level="v0.3.1_Level_3_ManualCurated",
        rationale="Co-eluting PTFE-cap / cross-container benzoate plasticizer pair (2.92 min): G0004 (LCAT_E_POS_0702, [M+H]+ +0.52 ppm) & G0005 (LCAT_E_POS_0760, [M+Na]+ -3.65 ppm) matching C20H22O5 Dipropylene glycol dibenzoate (PlastChem S119), co-eluting with G0030 [M+ACN+NH4]+ (LCAT_MC_CMP_0014) & G0029 [C10H11O2]+. Policy A2 -> EXCLUDE_UNANNOTATED_LEACHABLE.",
        adduct_map={"LCAT_E_POS_0702": "[M+H]+", "LCAT_E_POS_0760": "[M+Na]+"},
        is_mimic=False,
        max_ppm=5.0,
    )

    # 4C. G0013 (LCAT_MC_CMP_0005 / LCAT_MC_POS_0007) Paper Table S12 +10 mDa digit typo note (stays Level_5, UNANN)
    g0013_note = (
        "Unannotated Corning legacy MS1 entry: Canez & Li (2024) Table S12 m/z 317.1262 at 3.30 min reflects a "
        "probable +10 mDa digit transcription typo vs Bruker_UBQ_Eppendorf_CorningGlass_MSMS_Plan.xlsx "
        "(317.1162 = Dibutyl phthalate [M+K]+, +3.9 ppm); retained unannotated at Level_5 pending raw MS2."
    )
    comp_records["LCAT_MC_CMP_0005"]["annotation_rationale"] = g0013_note
    feat_records["LCAT_MC_POS_0007"]["annotation_rationale"] = g0013_note

    # ------------------------------------------------------------------
    # STAGE 5: Orbitrap Re-Anchoring of Shared Corning-Seeded Features (+ Decoupled Fisher 0018)
    # ------------------------------------------------------------------
    reanchor_log = []
    for fid, (new_mz, src_lbl) in ORBITRAP_REANCHOR_MZ.items():
        f = feat_records[fid]
        old_mz = float(f["canonical_mz"])
        f["canonical_mz"] = round(float(new_mz), 5)
        sp_mask = spec_df["feature_id"] == fid
        n_sp_upd = int(sp_mask.sum())
        if n_sp_upd > 0:
            spec_df.loc[sp_mask, "precursor_mz"] = round(float(new_mz), 5)
            spec_df.loc[sp_mask, "prec_offset_ppm"] = (
                (spec_df.loc[sp_mask, "obs_prec_mz"].astype(float) - float(new_mz)) / float(new_mz) * 1e6
            ).round(2)
            # Enforce strict <= precursor_mz + 2.0 Da peak cap if re-anchoring shifted precursor downward
            for idx_s in spec_df.index[sp_mask]:
                pks = json.loads(spec_df.at[idx_s, "peaks_json"])
                cap = float(new_mz) + 2.0
                if any(m > cap for m, _ in pks):
                    pks2 = [(m, i) for m, i in pks if m <= cap]
                    if pks2:
                        mx = max(i for _, i in pks2)
                        pks2 = [(round(m, 5), round(i / mx * 100.0, 3)) for m, i in pks2]
                        spec_df.at[idx_s, "peaks_json"] = json.dumps(pks2)
                        spec_df.at[idx_s, "n_peaks"] = len(pks2)
        reanchor_log.append((fid, old_mz, float(new_mz), round((float(new_mz) - old_mz) / old_mz * 1e6, 2), src_lbl, n_sp_upd))
    print(f"Stage 5 Re-anchored {len(reanchor_log)} features onto Fisher/Axygen Orbitrap canonical_mz:", flush=True)
    for rec in reanchor_log:
        print(f"    {rec[0]}: {rec[1]:.5f} -> {rec[2]:.5f} ({rec[3]:+.2f} ppm, {rec[4]}, updated {rec[5]} spectra)", flush=True)

    # ------------------------------------------------------------------
    # STAGE 6: Recompute Spectral Stats, Reconcile Touched Compounds, Hard Invariants & Export
    # ------------------------------------------------------------------
    recompute_feature_spectral_stats(feat_records, spec_df)

    feats_by_cid = defaultdict(list)
    for f in feat_records.values():
        feats_by_cid[f["compound_id"]].append(f)

    active_cids = [cid for cid in comp_records if cid in feats_by_cid]
    active_e_cmps = {cid for cid in active_cids if str(cid).startswith("LCAT_E_CMP_")}
    assert active_e_cmps == v013_e_cmp_ids, f"v0.1.3 LCAT_E_CMP_* drift!"
    assert v030_feat_ids.issubset(set(feat_records.keys())), f"v0.3.0 feature_id drift!"
    assert set(feat_records.keys()) - v030_feat_ids == {"LCAT_MC_POS_0018_CORN"}

    touched_fids = (
        set(demoted_fids)
        | set(ORBITRAP_REANCHOR_MZ.keys())
        | {
            "LCAT_MC_POS_0005", "LCAT_MC_POS_0018", "LCAT_MC_POS_0018_CORN",
            "LCAT_MC_POS_0029", "LCAT_MC_POS_0030",
            "LCAT_MC_POS_0004", "LCAT_MC_POS_0009", "LCAT_MC_POS_0006",
            "LCAT_MC_POS_0012", "LCAT_MC_POS_0019", "LCAT_MC_POS_0014",
            "LCAT_MC_POS_0023", "LCAT_MC_POS_0017", "LCAT_MC_POS_0021",
            "LCAT_E_POS_0702", "LCAT_E_POS_0760", "LCAT_MC_POS_0007",
        }
    )
    touched_cids = {feat_records[fid]["compound_id"] for fid in touched_fids} | {"LCAT_MC_CMP_0004", "LCAT_MC_CMP_0004_CORN"}

    for cid in active_cids:
        flist = feats_by_cid[cid]
        c = comp_records[cid]
        if cid in touched_cids:
            c["n_ion_features"] = len(flist)
            c["polarities"] = ";".join(sorted({f["polarity"] for f in flist}))
            c["paper_ids"] = ";".join(sorted({p for f in flist for p in clean_str(f["paper_id"]).split(";") if p}))
            c["in_original_paper"] = 1 if any(bool(f["in_original_paper"]) for f in flist) else 0
            c["paper_containers"] = sort_containers([p for f in flist for p in clean_str(f["paper_containers"]).split(";") if p])
            c["containers_list"] = sort_containers([p for f in flist for p in clean_str(f["containers_list"]).split(";") if p])
            c["n_containers"] = len([x for x in c["containers_list"].split(";") if x])
            c["is_cross_container"] = 1 if c["n_containers"] >= 2 else 0

            # Representative m/z = primary [M+H]+ / [M+NH4]+ or lowest canonical_mz (keeps homologue chains ordered cleanly)
            rep_f = min(flist, key=lambda f: (0 if clean_str(f["adduct"]) in ("[M+H]+", "[M-H]-") else 1, float(f["canonical_mz"])))
            c["rep_mz"] = round(float(rep_f["canonical_mz"]), 5)
            c["canonical_rt_dionex_min"] = round(float(np.median([float(f["canonical_rt_dionex_min"]) for f in flist])), 3)

            best_g = max((f["quality_grade"] for f in flist), key=lambda g: GRADE_RANK.get(g, 0))
            best_r = max((f["library_role"] for f in flist), key=lambda r: ROLE_RANK.get(r, 0))
            c["quality_grade"] = best_g
            c["library_role"] = best_r
            c["elution_profile"] = "continuous_bleed" if any(f["elution_profile"] == "continuous_bleed" for f in flist) else "chromatographic_peak"

        # Strict action precedence & hard invariants across ALL compounds
        all_acts = [c["recommended_action"]] + [f["recommended_action"] for f in flist]
        if c["is_endogenous_lipid_mimic"]:
            all_acts.append("WARN_QUANT_INTERFERENCE")
        if c["solvent_overlap_flag"]:
            all_acts.append("EXCLUDE_SOLVENT_BACKGROUND")
        best_act = max(all_acts, key=lambda a: ACTION_PRECEDENCE[a])

        # Hard Policy A2 guard: ZERO new non-L1/L2a promotions to EXCLUDE_CONFIRMED_EXOGENOUS
        if best_act == "EXCLUDE_CONFIRMED_EXOGENOUS" and cid not in v030_exog_cmp_ids:
            if c["schymanski_level"] not in ("Level_1", "Level_2a"):
                raise AssertionError(f"POLICY A2 VIOLATION on {cid}: {c['schymanski_level']}")

        # Hard Schymanski formula guard: 0 empty formulas on L1/L2a/L2b/L4
        if c["schymanski_level"] in ("Level_1", "Level_2a", "Level_2b", "Level_4"):
            assert clean_str(c.get("formula", "")), f"Empty formula on {cid} ({c['schymanski_level']})"

        c["recommended_action"] = best_act
        c["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[best_act]
        c["is_endogenous_lipid_mimic"] = 1 if (best_act == "WARN_QUANT_INTERFERENCE") else 0
        for f in flist:
            f["recommended_action"] = best_act
            f["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[best_act]
            f["is_endogenous_lipid_mimic"] = 1 if (best_act == "WARN_QUANT_INTERFERENCE") else 0
            f["schymanski_level"] = c["schymanski_level"]

    # Sync spectra.recommended_action
    feat_act_map = {fid: f["recommended_action"] for fid, f in feat_records.items()}
    spec_df["recommended_action"] = spec_df["feature_id"].map(feat_act_map)

    # Assemble clean DataFrames preserving exact column order from v0.3.0
    comp_cols = list(comp_df.columns)
    feat_cols = list(feat_df.columns)
    spec_cols = list(spec_df.columns)
    fce_cols = list(fce_df.columns)

    comp_df_out = pd.DataFrame([comp_records[cid] for cid in active_cids])[comp_cols].sort_values("compound_id").reset_index(drop=True)
    feat_df_out = pd.DataFrame(list(feat_records.values()))[feat_cols].sort_values("feature_id").reset_index(drop=True)
    primary_df_out = feat_df_out[feat_df_out["library_role"].isin(["PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED"])].reset_index(drop=True)
    cand_df_out = feat_df_out[feat_df_out["library_role"] == "CANDIDATE_MS1_POOL"].reset_index(drop=True)
    spec_df_out = spec_df[spec_cols].sort_values("spectrum_id").reset_index(drop=True)
    fce_df_out = pd.DataFrame(list(fce_map.values()))[fce_cols].sort_values(["feature_id", "container"]).reset_index(drop=True)
    quar_df_out = quar_df.copy()

    # Fill string columns cleanly (0 literal NaN)
    for df_c in (comp_df_out, feat_df_out, primary_df_out, cand_df_out):
        for col in df_c.columns:
            if df_c[col].dtype == object:
                df_c[col] = df_c[col].fillna("").astype(str)

    # Hard check: 0 Core_AHigh Corning spectra, exactly 15 Extended Corning B3 spectra
    cor_sp_out = spec_df_out[spec_df_out["source_spectrum_id"].astype(str).str.startswith("CORN2023_")]
    assert int(((cor_sp_out["quality_tier"] == "A_High") & (~cor_sp_out["ms2_conflict_flag"].astype(bool))).sum()) == 0
    assert int(cor_sp_out["quality_tier"].isin(EXTENDED_TIERS).sum()) == 15

    print(
        f"Final {VERSION} counts: compounds={len(comp_df_out)}, features={len(feat_df_out)} "
        f"(Primary={len(primary_df_out)}, Cand={len(cand_df_out)}), spectra={len(spec_df_out)}, "
        f"quar={len(quar_df_out)}, fce={len(fce_df_out)}, l1_std={len(l1_std_df)}",
        flush=True,
    )
    print(f"Schymanski (compounds):     {comp_df_out['schymanski_level'].value_counts().to_dict()}", flush=True)
    print(f"Schymanski (primary MS2):   {primary_df_out['schymanski_level'].value_counts().to_dict()}", flush=True)
    print(f"Actions (compounds):        {comp_df_out['recommended_action'].value_counts().to_dict()}", flush=True)
    print(f"Actions (features):         {feat_df_out['recommended_action'].value_counts().to_dict()}", flush=True)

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

    # Re-create SQLite with identical DDL to v0.3.0
    if SQLITE_PATH.exists():
        SQLITE_PATH.unlink()
    conn_src = sqlite3.connect(f"file:{snap_sql}?mode=ro", uri=True)
    ddl_rows = conn_src.execute(
        "SELECT sql FROM sqlite_master WHERE type IN ('table','index') AND sql IS NOT NULL AND name NOT LIKE 'sqlite_%'"
    ).fetchall()
    conn_src.close()

    conn = sqlite3.connect(str(SQLITE_PATH))
    conn.execute("PRAGMA foreign_keys = ON;")
    for (ddl,) in ddl_rows:
        conn.execute(ddl)
    for name, df in tables:
        df.to_sql(name, conn, if_exists="append", index=False)

    meta_kv = [
        ("version", VERSION),
        ("baseline_version", BASELINE_VERSION),
        ("baseline_git_commit", BASELINE_COMMIT),
        ("build_mode", "v031_option1_corning_glass_curation_patch"),
        ("containers", "Eppendorf;Fisher;Axygen;Corning"),
        ("corning_positioning", "Legacy 2023 Single-Platform Bruker CSV Reference (Grade C Extended / Grade D Candidate ONLY; 0 Corning-origin spectra in Core_AHigh)"),
        ("policy_a2", "Strict Schymanski Level_1/Level_2a only for new EXCLUDE_CONFIRMED_EXOGENOUS promotions; Level_2b/3/4/5 synthetic leachables remain EXCLUDE_UNANNOTATED_LEACHABLE"),
        ("policy_a3", "Conservative same-container Fisher/Axygen co-elution adduct grouping (<=0.10m, <=5ppm, 0 legacy LCAT_E_CMP_* merges)"),
        ("policy_a4", "Explicit elution_profile (continuous_bleed vs chromatographic_peak) preserving 100% of v0.3.0 feature_ids"),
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
    ic_res = conn.execute("PRAGMA integrity_check;").fetchone()[0]
    conn.close()
    assert len(fk_err) == 0, f"SQLite FK violations: {fk_err[:5]}"
    assert ic_res == "ok", f"SQLite integrity_check failed: {ic_res}"
    print("SQLite written (8 tables) & PRAGMA foreign_key_check = 0 violations!", flush=True)

    # Export MSP & MGF (Pos/Neg Core + Extended + Quarantine + Level1_Authentic_Standards)
    feat_map = feat_df_out.set_index("feature_id").to_dict("index")
    comp_map = comp_df_out.set_index("compound_id").to_dict("index")
    lib_counts = {}
    for pol, pol_full in [("Pos", "Positive"), ("Neg", "Negative")]:
        pspec = spec_df_out[spec_df_out["polarity"] == pol]
        core = pspec[(pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"].astype(bool))]
        ext = pspec[pspec["quality_tier"].isin(EXTENDED_TIERS)]

        n_core = write_standard_msp_and_mgf(
            core, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.mgf",
            pol_full,
        )
        n_ext = write_standard_msp_and_mgf(
            ext, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.mgf",
            pol_full,
        )
        lib_counts[f"{pol}_Core_AHigh"] = n_core
        lib_counts[f"{pol}_Extended"] = n_ext
        print(f"  Exported {pol}: Core_AHigh={n_core}, Extended={n_ext} (MSP+MGF)", flush=True)

    qmsp_v031 = qmsp_v030_txt.replace(f"VERSION={BASELINE_VERSION}", f"VERSION={VERSION}")
    (LIBS_DIR / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp").write_text(qmsp_v031, encoding="utf-8", newline="\n")
    lib_counts["Quarantine_RingingArtifacts_MSP"] = qmsp_v031.count("NAME:")

    n_l1_exp = write_level1_standards_msp_and_mgf(
        l1_std_df,
        LIBS_DIR / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.msp",
        LIBS_DIR / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.mgf",
    )
    lib_counts["Level1_Authentic_Standards"] = n_l1_exp
    print(f"  Exported Supplementary Level1_Authentic_Standards: {n_l1_exp} (MSP+MGF)", flush=True)

    # Remove obsolete v0.3.0 artifacts in ref_db/ (v0.3.0 is archived in Git commit 13fc4d5)
    removed_v030 = []
    if not args.keep_v030_files:
        for old_p in [
            REF_DB_ROOT / "lipid_cat_v0.3.0.sqlite",
            REF_DB_ROOT / "build_summary_v0.3.0.json",
            *sorted(LIBS_DIR.glob("LipidCAT_v0.3.0_*")),
        ]:
            if old_p.exists():
                old_p.unlink()
                removed_v030.append(str(old_p.relative_to(REPO_ROOT)))
        print(f"  Cleaned obsolete v0.3.0 ref_db artifacts: {len(removed_v030)} files", flush=True)

    # Write build_summary_v0.3.1.json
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
        "v031_corning_curation_patch": {
            "demoted_corning_b3_spectra": sorted(CORNING_DEMOTE_SPEC_IDS),
            "remaining_spotless_corning_b3_spectra": int(len(cor_b3_rem)),
            "corning_b3_by_polarity": cor_b3_rem["polarity"].value_counts().to_dict(),
            "corning_core_ahigh_spectra": 0,
            "decoupled_g0026_feature_id": "LCAT_MC_POS_0018_CORN",
            "decoupled_palmitone_compound_id": "LCAT_MC_CMP_0004_CORN",
            "warn_tg52_amine_adducts": ["LCAT_MC_POS_0029", "LCAT_MC_POS_0030"],
            "curated_ketone_triad_homologue_id": KETONE_HOM_ID,
            "curated_ketone_triad_compounds": ["LCAT_MC_CMP_0004_CORN", "LCAT_MC_CMP_0003", "LCAT_MC_CMP_0009"],
            "curated_dibenzoate_compounds": ["LCAT_MC_CMP_0012", "LCAT_MC_CMP_0014", "LCAT_E_CMP_0282"],
            "g0013_paper_typo_noted": "LCAT_MC_POS_0007",
            "orbitrap_reanchored_features": [
                {"feature_id": r[0], "old_mz": r[1], "new_mz": r[2], "delta_ppm": r[3], "source": r[4], "n_spectra": r[5]}
                for r in reanchor_log
            ],
        },
        "library_exports": lib_counts,
        "removed_v030_artifacts": removed_v030,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(REF_DB_ROOT / f"build_summary_{VERSION}.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\nLipidCAT {VERSION} build finished cleanly in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
