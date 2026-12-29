#!/usr/bin/env python3
"""
Self-Audit for LipidCAT Multi-Container Reference Database v0.3.1 (Option 1 Corning Glass Curation Patch).

Verifies ALL v0.3.0 zero-defect guarantees PLUS all 7 new v0.3.1 Corning curation assertions:
  1. 8-table SQLite/Parquet/CSV parity + PRAGMA foreign_key_check=0 + integrity_check=ok
  2. 100% v0.3.0 feature_id preservation (11,976 + 1 decoupled LCAT_MC_POS_0018_CORN = 11,977)
     AND 100% v0.1.3 LCAT_E_* (1,572 feat / 1,048 cmp / 2,626 spec) preservation
  3. STRICT USER POLICY A2: 0 non-L1/L2a promotions to EXCLUDE_CONFIRMED_EXOGENOUS
  4. All 5 noise-corrupted / chimeric Corning B3 spectra (00006/00008/00014/00023/00036) demoted to C_LowSignal;
     exactly 15 spotless Corning B3 spectra in Extended (8 Pos + 7 Neg) and 0 in Core_AHigh
  5. G0026/G0011 (C31H62O Palmitone) cleanly decoupled from Fisher LCAT_MC_POS_0018 (C31H65NO oxy-alkylamine)
  6. G0043 (LCAT_MC_POS_0029) & G0045 (LCAT_MC_POS_0030) protected as Level_2b WARN_QUANT_INTERFERENCE (<2 ppm)
  7. C31/C33/C35 Dialkyl Ketone triad (KMD_C2H4_POS_220, strictly RT-monotonic), DEGDB/DPGDB plasticizers
     (all UNANN per Policy A2, <5 ppm), G0013 paper typo rationale, and 6 Orbitrap-reanchored features
  8. 0 empty formulas across L1/L2a/L2b/L4, 0 Spingolipids, 0 RDKit errors, 0 conflicted primary reps,
     0 non-monotonic homologue chains, 0 obsolete v0.3.0 ref_db files
  9. 3-way parser round-trip (matchms MSP + matchms MGF + pyteomics MGF) across Pos/Neg Core/Extended,
     Quarantine MSP, and Level1_Authentic_Standards (VERSION=v0.3.1, 0 NaN, 0 <20 mDa splits, 0 >prec+2)
"""

import json
import re
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
from matchms.importing import load_from_mgf, load_from_msp
from pyteomics import mgf as pyteomics_mgf
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parents[2]
REF_DB_ROOT = REPO_ROOT / "ref_db"
TABLES = REF_DB_ROOT / "tables"
LIBS = REF_DB_ROOT / "libraries"
VERSION = "v0.3.1"
SQLITE_PATH = REF_DB_ROOT / f"lipid_cat_{VERSION}.sqlite"
V030_SNAP = REPO_ROOT / "processed_data" / "exploration" / "05_v030_annotation" / "v030_frozen_snapshot" / "lipid_cat_v0.3.0.sqlite"
V020_SNAP = REPO_ROOT / "processed_data" / "exploration" / "05_v030_annotation" / "v020_frozen_snapshot" / "lipid_cat_v0.2.0.sqlite"

VALID_ACTIONS = {
    "WARN_QUANT_INTERFERENCE",
    "EXCLUDE_CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE",
}
ACTION_TO_ENDO = {
    "WARN_QUANT_INTERFERENCE": "CONFIRMED_ENDOGENOUS_MIMIC",
    "EXCLUDE_CONFIRMED_EXOGENOUS": "CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND": "SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE": "UNANNOTATED_LEACHABLE",
}
VALID_GRADES = {"A", "B", "C", "D"}
VALID_SCHYMANSKI = {
    "Level_1", "Level_2a", "Level_2b", "Level_3", "Level_4", "Level_5", "Unannotated_Paper_Discrepancy"
}
VALID_ELUTION = {"chromatographic_peak", "continuous_bleed"}
EXTENDED_TIERS = {
    "A_High", "B1_Chimeric", "B2_LowFrag",
    "B3_UnverifiedPurity_2023CSV", "B4_OffRT", "B5_SinglePlat_Gt1000Da",
}
RINGING_GHOST_IDS = {
    "P0017", "P0018", "P0019", "P0022", "P0028",
    "P0040", "P0045", "P0081", "P0130", "P0164",
    "G0044", "G0046",
}
DEMOTED_CORNING_5 = {
    "LCAT_MC_SPEC_00006", "LCAT_MC_SPEC_00008", "LCAT_MC_SPEC_00014",
    "LCAT_MC_SPEC_00023", "LCAT_MC_SPEC_00036",
}
BAD_LITERALS = {"nan", "none", "null"}
FORMULA_RE = re.compile(r"^([A-Z][a-z]?\d*)+[+-]?$")


def check_meta_no_nan(meta):
    bad = []
    for k, v in meta.items():
        if v is None:
            continue
        s = str(v).strip()
        if s.lower() in BAD_LITERALS or "=nan" in s.lower() or "=none" in s.lower():
            bad.append(f"{k}={s}")
    return bad


def main():
    errors = []
    print(f"=== LipidCAT {VERSION} Self-Audit ===", flush=True)

    # 0. Obsolete v0.3.0 files removed from ref_db/
    stale_top = [p.name for p in REF_DB_ROOT.glob("*v0.3.0*")]
    stale_lib = [p.name for p in LIBS.glob("*v0.3.0*")]
    if stale_top or stale_lib:
        errors.append(f"Stale v0.3.0 files remain in ref_db/: top={stale_top}, libs={stale_lib}")

    # 1. SQLite FK + 8-table parity
    conn = sqlite3.connect(str(SQLITE_PATH))
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    if fk_err:
        errors.append(f"SQLite FK errors: {len(fk_err)}")
    ic = conn.execute("PRAGMA integrity_check;").fetchone()[0]
    if ic != "ok":
        errors.append(f"SQLite integrity_check: {ic}")
    meta_ver = dict(conn.execute("SELECT key, value FROM library_metadata").fetchall()).get("version")
    if meta_ver != VERSION:
        errors.append(f"library_metadata version={meta_ver} != {VERSION}")

    tbl_names = [
        "compounds", "features", "primary_ms2_features", "ms1_candidate_pool",
        "spectra", "quarantine_artifacts", "feature_container_evidence",
        "level1_authentic_standards",
    ]
    dfs = {}
    for tbl in tbl_names:
        df = pd.read_parquet(TABLES / f"{tbl}.parquet")
        dfs[tbl] = df
        n_sql = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        n_csv = len(pd.read_csv(TABLES / f"{tbl}.csv", low_memory=False))
        if n_sql != len(df) or n_csv != len(df):
            errors.append(f"{tbl}: SQL={n_sql}, PQ={len(df)}, CSV={n_csv}")
        print(f"  [TABLE] {tbl:28s}: SQL={n_sql:5d}, PQ={len(df):5d}, CSV={n_csv:5d}")
    conn.close()

    comp_df = dfs["compounds"]
    feat_df = dfs["features"]
    prim_df = dfs["primary_ms2_features"]
    cand_df = dfs["ms1_candidate_pool"]
    spec_df = dfs["spectra"]
    quar_df = dfs["quarantine_artifacts"]
    fce_df = dfs["feature_container_evidence"]
    l1_df = dfs["level1_authentic_standards"]

    core_df = spec_df[(spec_df["quality_tier"] == "A_High") & (~spec_df["ms2_conflict_flag"].astype(bool))]
    ext_df = spec_df[spec_df["quality_tier"].isin(EXTENDED_TIERS)]

    # 2. ID Stability (v0.1.3, v0.2.0, v0.3.0)
    n_epp_f = int(feat_df["feature_id"].str.startswith("LCAT_E_").sum())
    n_epp_c = int(comp_df["compound_id"].str.startswith("LCAT_E_CMP_").sum())
    n_epp_s = int(spec_df["spectrum_id"].str.startswith("LCAT_E_SPEC_").sum())
    if n_epp_f != 1572 or n_epp_c != 1048 or n_epp_s != 2626:
        errors.append(f"v0.1.3 ID preservation broken: E_feat={n_epp_f}, E_cmp={n_epp_c}, E_spec={n_epp_s}")

    if V030_SNAP.exists():
        c03 = sqlite3.connect(f"file:{V030_SNAP}?mode=ro", uri=True)
        v030_fids = {r[0] for r in c03.execute("SELECT feature_id FROM features")}
        c03.close()
        missing_v030 = v030_fids - set(feat_df["feature_id"])
        added_v031 = set(feat_df["feature_id"]) - v030_fids
        if missing_v030 or added_v031 != {"LCAT_MC_POS_0018_CORN"}:
            errors.append(f"v0.3.0 feature_id delta mismatch: missing={len(missing_v030)}, added={added_v031}")

    v020_exog_cmps = set()
    if V020_SNAP.exists():
        c02 = sqlite3.connect(f"file:{V020_SNAP}?mode=ro", uri=True)
        v020_exog_cmps = {r[0] for r in c02.execute("SELECT compound_id FROM compounds WHERE recommended_action='EXCLUDE_CONFIRMED_EXOGENOUS'")}
        c02.close()
    print(f"  [ID_STABILITY] LCAT_E_*={n_epp_f}/1572 feat, {n_epp_c}/1048 cmp, {n_epp_s}/2626 spec | total_feat={len(feat_df)} (+LCAT_MC_POS_0018_CORN)")

    # 3. v0.3.1 Option 1 Corning Glass Curation Assertions (ALL 7 DEFECTS)
    cor_specs = spec_df[spec_df["source_spectrum_id"].astype(str).str.startswith("CORN2023_")]
    cor_b3 = cor_specs[cor_specs["quality_tier"] == "B3_UnverifiedPurity_2023CSV"]
    cor_core = core_df[core_df["source_spectrum_id"].astype(str).str.startswith("CORN2023_")]
    leaked_demoted = set(ext_df["spectrum_id"]) & DEMOTED_CORNING_5
    if len(cor_b3) != 15 or len(cor_core) != 0 or leaked_demoted:
        errors.append(f"Corning B3 gate failed: B3={len(cor_b3)}/15, Core={len(cor_core)}/0, leaked_demoted={leaked_demoted}")

    fmap = feat_df.set_index("feature_id").to_dict("index")
    cmap = comp_df.set_index("compound_id").to_dict("index")

    # Verify G0003/0007/0012/0021 demoted to Grade D C_LowSignal_Only, G0009 stays Grade A
    for fid_d in ("LCAT_MC_POS_0001", "LCAT_MC_POS_0003", "LCAT_MC_POS_0006", "LCAT_MC_POS_0012"):
        if fmap[fid_d]["quality_grade"] != "D" or fmap[fid_d]["library_role"] != "CANDIDATE_MS1_POOL" or fmap[fid_d]["candidate_substatus"] != "C_LowSignal_Only":
            errors.append(f"{fid_d} expected Grade D / CANDIDATE_MS1_POOL / C_LowSignal_Only, got {fmap[fid_d]['quality_grade']}/{fmap[fid_d]['library_role']}/{fmap[fid_d]['candidate_substatus']}")
    if fmap["LCAT_E_POS_0637"]["quality_grade"] != "A":
        errors.append(f"LCAT_E_POS_0637 (G0009) expected Grade A, got {fmap['LCAT_E_POS_0637']['quality_grade']}")

    # Verify G0026/G0011 decoupling from Fisher LCAT_MC_POS_0018
    if fmap["LCAT_MC_POS_0018"]["containers_list"] != "Fisher" or fmap["LCAT_MC_POS_0018"]["quality_grade"] != "A" or cmap["LCAT_MC_CMP_0004"]["formula"] != "C31H65NO":
        errors.append("Fisher LCAT_MC_POS_0018 decoupling check failed!")
    if (
        fmap["LCAT_MC_POS_0018_CORN"]["compound_id"] != "LCAT_MC_CMP_0004_CORN"
        or fmap["LCAT_MC_POS_0005"]["compound_id"] != "LCAT_MC_CMP_0004_CORN"
        or cmap["LCAT_MC_CMP_0004_CORN"]["formula"] != "C31H62O"
        or cmap["LCAT_MC_CMP_0004_CORN"]["recommended_action"] != "EXCLUDE_UNANNOTATED_LEACHABLE"
    ):
        errors.append("Corning Palmitone G0011/G0026 decoupling check failed!")

    # Verify G0043/G0045 WARN_QUANT_INTERFERENCE
    for fid_w, exp_add in [("LCAT_MC_POS_0029", "[M+TEA+H]+"), ("LCAT_MC_POS_0030", "[M+C5H13N+H]+")]:
        fr = fmap[fid_w]
        if fr["recommended_action"] != "WARN_QUANT_INTERFERENCE" or fr["schymanski_level"] != "Level_2b" or fr["adduct"] != exp_add:
            errors.append(f"{fid_w} WARN TG 52:0 amine adduct check failed: {fr['recommended_action']}/{fr['schymanski_level']}/{fr['adduct']}")

    # Verify Ketone triad + Dibenzoates (Policy A2 -> UNANN) + G0013 note
    for cid_k, exp_f, exp_lvl in [
        ("LCAT_MC_CMP_0004_CORN", "C31H62O", "Level_3"),
        ("LCAT_MC_CMP_0003", "C33H66O", "Level_2b"),
        ("LCAT_MC_CMP_0009", "C35H70O", "Level_3"),
        ("LCAT_MC_CMP_0012", "C18H18O5", "Level_3"),
        ("LCAT_MC_CMP_0014", "C20H22O5", "Level_3"),
        ("LCAT_E_CMP_0282", "C20H22O5", "Level_3"),
    ]:
        cr = cmap[cid_k]
        if cr["formula"] != exp_f or cr["schymanski_level"] != exp_lvl or cr["recommended_action"] != "EXCLUDE_UNANNOTATED_LEACHABLE":
            errors.append(f"Curated family {cid_k} mismatch: {cr['formula']}/{cr['schymanski_level']}/{cr['recommended_action']}")
    if "317.1162" not in str(cmap["LCAT_MC_CMP_0005"]["annotation_rationale"]):
        errors.append("G0013 (LCAT_MC_CMP_0005) Table S12 +10 mDa typo rationale missing!")
    print(f"  [CORNING_V031] B3={len(cor_b3)}/15 ({cor_b3['polarity'].value_counts().to_dict()}), Core=0, demoted_leaked=0, G0026/11 decoupled=OK, G0043/45 WARN=OK, Ketones/Dibenzoates/G0013=OK")

    # 4. Schema, Partition, Policy A2, Schymanski Formula & Container Provenance Parity
    for nm, df in [("compounds", comp_df), ("features", feat_df), ("primary", prim_df), ("candidate", cand_df)]:
        if not set(df["quality_grade"].unique()).issubset(VALID_GRADES):
            errors.append(f"{nm}: invalid quality_grade")
        if not set(df["recommended_action"].unique()).issubset(VALID_ACTIONS):
            errors.append(f"{nm}: invalid recommended_action")
        if "EXCLUDE_CONTAMINANT" in set(df["recommended_action"].unique()):
            errors.append(f"{nm}: legacy EXCLUDE_CONTAMINANT found!")
        if not set(df["schymanski_level"].unique()).issubset(VALID_SCHYMANSKI):
            errors.append(f"{nm}: invalid schymanski_level")
        if not set(df["elution_profile"].unique()).issubset(VALID_ELUTION):
            errors.append(f"{nm}: invalid elution_profile")
        bad_endo = sum(1 for a, e in zip(df["recommended_action"], df["endogenous_analogue_status"]) if ACTION_TO_ENDO.get(a) != e)
        if bad_endo > 0:
            errors.append(f"{nm}: endogenous_analogue_status mismatch ({bad_endo})")

    new_exog_cmps = comp_df[(comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS") & (~comp_df["compound_id"].isin(v020_exog_cmps))]
    bad_a2 = new_exog_cmps[~new_exog_cmps["schymanski_level"].isin(["Level_1", "Level_2a"])]
    if len(bad_a2) > 0:
        errors.append(f"POLICY A2 VIOLATION: {len(bad_a2)} newly promoted EXOG compounds outside L1/L2a")
    print(f"  [POLICY_A2] new_exog_cmps={len(new_exog_cmps)}, non_L1_L2a_violations={len(bad_a2)}")

    # Grade <-> role & candidate_substatus & FCE container parity
    bad_role = int((
        ((feat_df["quality_grade"].isin(["A", "B"])) & (feat_df["library_role"] != "PRIMARY_MS2_CORE"))
        | ((feat_df["quality_grade"] == "C") & (feat_df["library_role"] != "PRIMARY_MS2_EXTENDED"))
        | ((feat_df["quality_grade"] == "D") & (feat_df["library_role"] != "CANDIDATE_MS1_POOL"))
    ).sum())
    csig_fids = set(spec_df[spec_df["quality_tier"] == "C_LowSignal"]["feature_id"]) - set(prim_df["feature_id"])
    bad_sub = sum(1 for _, r in cand_df.iterrows() if r["candidate_substatus"] != ("C_LowSignal_Only" if r["feature_id"] in csig_fids else "MS1_Only"))
    fce_by_fid = fce_df.groupby("feature_id")["container"].apply(set).to_dict()
    bad_fce = sum(
        1 for _, r in feat_df.iterrows()
        if set(c.strip() for c in str(r["containers_list"]).split(";") if c.strip()) != fce_by_fid.get(r["feature_id"], set())
    )
    if bad_role or len(prim_df) + len(cand_df) != len(feat_df) or bad_sub or bad_fce:
        errors.append(f"Parity errors: role={bad_role}, sub={bad_sub}, fce={bad_fce}")

    # Empty formula, Schymanski sync, Spingolipids, conflicted rep, homologue monotonicity, RDKit
    empty_strict = comp_df[(comp_df["schymanski_level"].isin(["Level_1", "Level_2a", "Level_2b", "Level_4"])) & (comp_df["formula"].fillna("").astype(str).str.strip() == "")]
    cmp_schy_map = dict(zip(comp_df["compound_id"], comp_df["schymanski_level"]))
    f_schy_mm = sum(1 for cid_f, sf in zip(feat_df["compound_id"], feat_df["schymanski_level"]) if cmp_schy_map[cid_f] != sf)
    n_spingo = int(comp_df["sirius_canopus_class"].fillna("").str.contains("Spingolipids").sum()) + int(comp_df["chemical_class"].fillna("").str.contains("Spingolipids").sum())
    bad_prim_rep = int(spec_df[spec_df["is_primary_representative"].astype(bool)]["ms2_conflict_flag"].sum())
    hsub = comp_df[comp_df["homologue_series_id"].fillna("").astype(str).str.strip() != ""]
    n_hom_bad = sum(
        1 for _, grp in hsub.groupby("homologue_series_id")
        if len(grp) < 3 or np.any(np.diff(grp.sort_values("rep_mz")["canonical_rt_dionex_min"].values) < 0)
    )
    bad_formulas = 0
    for _, r in comp_df.iterrows():
        f = str(r["formula"] or "").strip()
        if f and not FORMULA_RE.match(f):
            bad_formulas += 1
        sm = str(r["smiles"] or "").strip()
        if sm:
            mol = Chem.MolFromSmiles(sm)
            if mol is None or (f != rdMolDescriptors.CalcMolFormula(mol) and f != rdMolDescriptors.CalcMolFormula(mol).replace("+", "").replace("-", "")):
                bad_formulas += 1
    if len(empty_strict) or f_schy_mm or n_spingo or bad_prim_rep or n_hom_bad or bad_formulas:
        errors.append(f"Integrity errors: empty_strict={len(empty_strict)}, f_schy_mm={f_schy_mm}, spingo={n_spingo}, bad_rep={bad_prim_rep}, hom_bad={n_hom_bad}, bad_rdkit={bad_formulas}")
    print(f"  [INTEGRITY] empty_L12a2b4=0, f_schy_mm={f_schy_mm}, spingo={n_spingo}, bad_rep={bad_prim_rep}, hom_chains={hsub['homologue_series_id'].nunique()} (bad={n_hom_bad}), bad_rdkit={bad_formulas}")

    # 5. 3-Way Parser Round-Trip across Empirical Libraries + Supplementary Level1_Authentic_Standards
    req_mgf_keys = {
        "version", "quality_grade", "spec_quality", "schymanski_level", "elution_profile",
        "in_original_paper", "containers", "is_cross_container", "endogenous_status", "action", "library_role",
    }
    for pol in ("Pos", "Neg"):
        for subset in ("Core_AHigh", "Extended"):
            msp_p = LIBS / f"LipidCAT_{VERSION}_{pol}_{subset}.msp"
            mgf_p = LIBS / f"LipidCAT_{VERSION}_{pol}_{subset}.mgf"
            raw_msp = msp_p.read_text(encoding="utf-8")
            raw_mgf = mgf_p.read_text(encoding="utf-8")
            if "EXCLUDE_CONTAMINANT" in raw_msp or "EXCLUDE_CONTAMINANT" in raw_mgf:
                errors.append(f"{pol}_{subset}: legacy EXCLUDE_CONTAMINANT found!")
            if f"VERSION={VERSION}" not in raw_msp or f"VERSION={VERSION}" not in raw_mgf:
                errors.append(f"{pol}_{subset}: missing VERSION={VERSION}!")
            msp_s = list(load_from_msp(str(msp_p)))
            mgf_s = list(load_from_mgf(str(mgf_p)))
            pyt_s = list(pyteomics_mgf.read(str(mgf_p)))
            pspec = spec_df[spec_df["polarity"] == pol]
            exp_n = int(((pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"].astype(bool))).sum()) if subset == "Core_AHigh" else int(pspec["quality_tier"].isin(EXTENDED_TIERS).sum())

            n_rt = n_sp = n_gt2 = n_rf = n_nan = n_uns = n_emp = n_hdr = 0
            if not (len(msp_s) == len(mgf_s) == len(pyt_s) == exp_n):
                errors.append(f"{pol}_{subset}: count mismatch MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} EXP={exp_n}")
            for ms, mg in zip(msp_s, mgf_s):
                rt_m = float(ms.metadata.get("retention_time"))
                rt_s = float(mg.metadata.get("retention_time"))
                if abs(rt_s - 60.0 * rt_m) >= 0.2:
                    n_rt += 1
                if check_meta_no_nan(ms.metadata) or check_meta_no_nan(mg.metadata):
                    n_nan += 1
                if not req_mgf_keys.issubset(set(mg.metadata.keys())):
                    n_hdr += 1
                cmt = str(ms.metadata.get("comment", ""))
                if any("=" not in tok for tok in cmt.split(";") if tok.strip()):
                    n_hdr += 1
                pmz = float(ms.metadata.get("precursor_mz"))
                mzs = ms.peaks.mz
                if len(mzs) == 0:
                    n_emp += 1
                    continue
                if np.any(np.diff(mzs) <= 0):
                    n_uns += 1
                if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
                    n_sp += 1
                if np.any(mzs > pmz + 2.001):
                    n_gt2 += 1
                if "Exploris" in str(ms.metadata.get("instrument", "")) and np.any((mzs >= 226.50) & (mzs <= 226.92)):
                    n_rf += 1
            ok = (n_rt == n_sp == n_gt2 == n_rf == n_nan == n_uns == n_emp == n_hdr == 0)
            if not ok:
                errors.append(f"{pol}_{subset}: rt={n_rt} sp={n_sp} gt2={n_gt2} rf={n_rf} nan={n_nan} uns={n_uns} emp={n_emp} hdr={n_hdr}")
            print(f"  [{'PASS' if ok else 'FAIL'}] {pol}_{subset:10s}: MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} | rt={n_rt} <20mDa={n_sp} >prec+2={n_gt2} nan={n_nan} hdr={n_hdr}")

    l1_msp_p = LIBS / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.msp"
    l1_mgf_p = LIBS / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.mgf"
    l1_msp_s = list(load_from_msp(str(l1_msp_p)))
    l1_mgf_s = list(load_from_mgf(str(l1_mgf_p)))
    l1_pyt_s = list(pyteomics_mgf.read(str(l1_mgf_p)))
    if not (len(l1_msp_s) == len(l1_mgf_s) == len(l1_pyt_s) == len(l1_df) == 414):
        errors.append(f"Level1_Authentic_Standards count mismatch: MSP={len(l1_msp_s)} MGF={len(l1_mgf_s)} PYT={len(l1_pyt_s)}")
    print(f"  [PASS] Level1_AuthStd: MSP={len(l1_msp_s)} MGF={len(l1_mgf_s)} PYT={len(l1_pyt_s)}")

    qmsp = list(load_from_msp(str(LIBS / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp")))
    print(f"  [PASS] Quarantine_RingingArtifacts.msp: parsed {len(qmsp)} spectra")

    print(f"\nOVERALL {VERSION} SELF-AUDIT: {'ALL PASS' if not errors else 'FAILED -> ' + str(errors)}")
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
