"""
Self-Audit for LipidCAT Multi-Container Reference Database v0.2.0.
Verifies 7-table SQLite/Parquet/CSV parity, PRAGMA foreign_key_check=0,
zero-drift v0.1.3 LCAT_E_* IDs, 3-dimension explicit schema invariants,
all v0.1.3 + v0.2.0 zero-defect spectral/chemical/merge/safety guarantees,
and 3-way MSP/MGF parser round-trip (matchms + pyteomics).
"""

import json
import math
import re
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
from matchms.importing import load_from_mgf, load_from_msp
from pyteomics import mgf as pyteomics_mgf
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

REPO_ROOT = Path(__file__).resolve().parents[2]
REF_DB_ROOT = REPO_ROOT / "ref_db"
TABLES = REF_DB_ROOT / "tables"
LIBS = REF_DB_ROOT / "libraries"
VERSION = "v0.2.0"
SQLITE_PATH = REF_DB_ROOT / f"lipid_cat_{VERSION}.sqlite"
SPLASH_CSV = REPO_ROOT / "processed_data" / "lipid_cat_eppendorf_v1" / "inputs" / "splash_standards_all_adducts.csv"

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
VALID_ROLES = {"PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED", "CANDIDATE_MS1_POOL"}
VALID_GRADES = {"A", "B", "C", "D"}
EXTENDED_TIERS = {
    "A_High",
    "B1_Chimeric",
    "B2_LowFrag",
    "B3_UnverifiedPurity_2023CSV",
    "B4_OffRT",
    "B5_SinglePlat_Gt1000Da",
}
RINGING_GHOST_IDS = {
    "P0017", "P0018", "P0019", "P0022", "P0028",
    "P0040", "P0045", "P0081", "P0130", "P0164",
    "G0044", "G0046",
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

    # 1. SQLite FK + 7-table parity
    conn = sqlite3.connect(str(SQLITE_PATH))
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    if fk_err:
        errors.append(f"SQLite FK errors: {len(fk_err)}")
    ic = conn.execute("PRAGMA integrity_check;").fetchone()[0]
    if ic != "ok":
        errors.append(f"SQLite integrity_check: {ic}")

    tbl_names = [
        "compounds", "features", "primary_ms2_features", "ms1_candidate_pool",
        "spectra", "quarantine_artifacts", "feature_container_evidence",
    ]
    dfs = {}
    for tbl in tbl_names:
        df = pd.read_parquet(TABLES / f"{tbl}.parquet")
        dfs[tbl] = df
        n_sql = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        n_csv = len(pd.read_csv(TABLES / f"{tbl}.csv", low_memory=False))
        if n_sql != len(df) or n_csv != len(df):
            errors.append(f"{tbl}: SQL={n_sql}, PQ={len(df)}, CSV={n_csv}")
        print(f"  [TABLE] {tbl:26s}: SQL={n_sql:5d}, PQ={len(df):5d}, CSV={n_csv:5d}")
    conn.close()

    comp_df = dfs["compounds"]
    feat_df = dfs["features"]
    prim_df = dfs["primary_ms2_features"]
    cand_df = dfs["ms1_candidate_pool"]
    spec_df = dfs["spectra"]
    quar_df = dfs["quarantine_artifacts"]
    fce_df = dfs["feature_container_evidence"]

    core_df = spec_df[(spec_df["quality_tier"] == "A_High") & (~spec_df["ms2_conflict_flag"].astype(bool))]
    ext_df = spec_df[spec_df["quality_tier"].isin(EXTENDED_TIERS)]

    # 2. v0.1.3 ID Stability (all 1,572 LCAT_E_* features + 1,048 LCAT_E_CMP_* + 2,626 LCAT_E_SPEC_* preserved!)
    n_epp_f = int(feat_df["feature_id"].str.startswith("LCAT_E_").sum())
    n_epp_c = int(comp_df["compound_id"].str.startswith("LCAT_E_CMP_").sum())
    n_epp_s = int(spec_df["spectrum_id"].str.startswith("LCAT_E_SPEC_").sum())
    if n_epp_f != 1572 or n_epp_c != 1048 or n_epp_s != 2626:
        errors.append(f"v0.1.3 ID preservation broken: E_feat={n_epp_f}/1572, E_cmp={n_epp_c}/1048, E_spec={n_epp_s}/2626")
    if int((feat_df[feat_df["feature_id"].str.startswith("LCAT_E_")]["legacy_v013_feature_id"] != feat_df[feat_df["feature_id"].str.startswith("LCAT_E_")]["feature_id"]).sum()) > 0:
        errors.append("legacy_v013_feature_id mismatch on LCAT_E_* features!")
    print(f"  [ID_STABILITY] LCAT_E_* preserved: features={n_epp_f}/1572, compounds={n_epp_c}/1048, spectra={n_epp_s}/2626")

    # 3. 3-Dimension Schema & Exact Partition Checks
    for nm, df in [("compounds", comp_df), ("features", feat_df), ("primary", prim_df), ("candidate", cand_df)]:
        if not set(df["quality_grade"].unique()).issubset(VALID_GRADES):
            errors.append(f"{nm}: invalid quality_grade")
        if not set(df["recommended_action"].unique()).issubset(VALID_ACTIONS):
            errors.append(f"{nm}: invalid recommended_action")
        if "EXCLUDE_CONTAMINANT" in set(df["recommended_action"].unique()):
            errors.append(f"{nm}: legacy EXCLUDE_CONTAMINANT found!")
        bad_endo = sum(1 for a, e in zip(df["recommended_action"], df["endogenous_analogue_status"]) if ACTION_TO_ENDO.get(a) != e)
        if bad_endo > 0:
            errors.append(f"{nm}: endogenous_analogue_status != 1:1 map of recommended_action ({bad_endo})")

    # Exact grade <-> role mapping
    bad_role_map = int((
        ((feat_df["quality_grade"].isin(["A", "B"])) & (feat_df["library_role"] != "PRIMARY_MS2_CORE"))
        | ((feat_df["quality_grade"] == "C") & (feat_df["library_role"] != "PRIMARY_MS2_EXTENDED"))
        | ((feat_df["quality_grade"] == "D") & (feat_df["library_role"] != "CANDIDATE_MS1_POOL"))
    ).sum())
    if bad_role_map > 0:
        errors.append(f"quality_grade <-> library_role mismatches: {bad_role_map}")
    if len(prim_df) + len(cand_df) != len(feat_df):
        errors.append(f"Partition mismatch: {len(prim_df)}+{len(cand_df)} != {len(feat_df)}")
    if set(prim_df["feature_id"]) != set(feat_df[feat_df["quality_grade"].isin(["A", "B", "C"])]["feature_id"]):
        errors.append("primary_ms2_features != Grade A/B/C")
    if set(cand_df["feature_id"]) != set(feat_df[feat_df["quality_grade"] == "D"]["feature_id"]):
        errors.append("ms1_candidate_pool != Grade D")
    # Action propagation consistency
    cmp_act = dict(zip(comp_df["compound_id"], comp_df["recommended_action"]))
    f_act = dict(zip(feat_df["feature_id"], feat_df["recommended_action"]))
    if any(r["recommended_action"] != cmp_act[r["compound_id"]] for _, r in feat_df.iterrows()):
        errors.append("features.recommended_action != compounds.recommended_action")
    if any(r["recommended_action"] != f_act[r["feature_id"]] for _, r in spec_df.iterrows()):
        errors.append("spectra.recommended_action != features.recommended_action")
    print(f"  [3DIM_SCHEMA] grades={feat_df['quality_grade'].value_counts().sort_index().to_dict()} | actions_cmp={comp_df['recommended_action'].value_counts().to_dict()}")

    # 4. Specific v0.2.0 Required Scientific Upgrades & Merge Guards
    for fid_w, lbl in [("LCAT_E_POS_0660", "TG 48:0"), ("LCAT_E_POS_0625", "TG 52:0"), ("LCAT_E_POS_0637", "TG 54:0"), ("LCAT_E_POS_1229", "TG 50:0")]:
        act = f_act.get(fid_w)
        if act != "WARN_QUANT_INTERFERENCE":
            errors.append(f"Expected {fid_w} ({lbl}) to be WARN_QUANT_INTERFERENCE, got {act}")
    for fid_e, lbl in [("LCAT_E_POS_0250", "DBP [M+H]+"), ("LCAT_E_POS_0201", "DBP [M+Na]+"), ("LCAT_E_POS_0245", "DBP [2M+Na]+"), ("LCAT_E_POS_0230", "MBP/DBP in-src")]:
        act = f_act.get(fid_e)
        if act != "EXCLUDE_CONFIRMED_EXOGENOUS":
            errors.append(f"Expected {fid_e} ({lbl}) to be EXCLUDE_CONFIRMED_EXOGENOUS, got {act}")
    # Verify G0006 did NOT merge into LCAT_E_POS_0261
    f261 = feat_df[feat_df["feature_id"] == "LCAT_E_POS_0261"].iloc[0]
    if "G0006" in str(f261["paper_id"]) or "Corning" in str(f261["containers_list"]):
        errors.append("G0006 erroneously merged into LCAT_E_POS_0261!")
    # Verify Palmitamide exists as WARN_QUANT_INTERFERENCE and did NOT merge into LCAT_E_POS_0433
    f433 = feat_df[feat_df["feature_id"] == "LCAT_E_POS_0433"].iloc[0]
    if f433["recommended_action"] == "WARN_QUANT_INTERFERENCE":
        errors.append("Palmitamide erroneously merged into LCAT_E_POS_0433!")
    palm_cmps = comp_df[comp_df["structural_name"].fillna("").str.contains("Palmitamide", case=False)]
    if len(palm_cmps) == 0 or not (palm_cmps["recommended_action"] == "WARN_QUANT_INTERFERENCE").all():
        errors.append("Palmitamide missing or not WARN_QUANT_INTERFERENCE!")
    print(f"  [SCI_CHECKS] TG 48-54:0=WARN, DBP=EXOG, G0006!=0261, Palmitamide!=0433 (n_palm_cmp={len(palm_cmps)})")

    # 5. Zero-Leak Checks: 13 Ringing Ghosts, 0 Solvent in Quarantine, 0 SPLASH M0 Leaks
    ghost_in_feat = feat_df[feat_df["paper_id"].fillna("").apply(lambda s: any(p in RINGING_GHOST_IDS for p in str(s).split(";")))]
    n_ghost_quar = int((quar_df["artifact_type"] == "bruker_qtof_ringing_ghost").sum())
    n_solv_quar = int(quar_df["artifact_type"].str.contains("solvent", case=False, na=False).sum())
    if len(ghost_in_feat) > 0 or n_ghost_quar != 13:
        errors.append(f"Ghost check failed: in_feat={len(ghost_in_feat)}, in_quar={n_ghost_quar} (expected 13)")
    if n_solv_quar > 0:
        errors.append(f"Solvent rows in quarantine_artifacts: {n_solv_quar}")

    sp = pd.read_csv(SPLASH_CSV)
    m0_primary = {
        "[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+", "[M-H2O+H]+",
        "[2M+H]+", "[2M+NH4]+", "[2M+Na]+",
        "[M-H]-", "[M+HCOO]-", "[M-CH3]-", "[2M-H]-", "[M+Cl]-", "[M+CH3COO]-",
    }
    sp_m0 = sp[(sp["isotopologue_type"].fillna("M0") == "M0") & (sp["adduct"].isin(m0_primary))]
    splash_m0_leaks = 0
    for pol in ("Pos", "Neg"):
        sf = feat_df[feat_df["polarity"] == pol]
        ss = sp_m0[sp_m0["polarity"] == pol]
        if len(ss) == 0:
            continue
        smzs = ss["theoretical_mz"].values.astype(float)
        srts = ss["avg_rt_dionex_min"].values.astype(float)
        for mz, rt in zip(sf["canonical_mz"].values, sf["canonical_rt_dionex_min"].values):
            if np.any((np.abs(smzs - mz) / mz * 1e6 <= 15.0) & (np.abs(srts - rt) <= 1.0)):
                splash_m0_leaks += 1
    if splash_m0_leaks > 0:
        errors.append(f"SPLASH M0 primary leaks: {splash_m0_leaks}")
    print(f"  [ZERO_LEAK] ghosts_in_feat={len(ghost_in_feat)}, ghosts_quar={n_ghost_quar}/13, solv_quar={n_solv_quar}, splash_m0={splash_m0_leaks}")

    # 6. Chemical & Structural Hygiene (RDKit formulas, positive charges, non-negative RTs, 0 duplicate default adducts)
    bad_chg = int((feat_df["charge"] <= 0).sum())
    neg_rts = sum(int((feat_df[c].dropna() < 0.0).sum()) for c in ["canonical_rt_dionex_min", "rt_bruker_min", "rt_qehf_min", "rt_agilent_min", "rt_exploris_min"])
    bad_formulas = 0
    for _, r in comp_df.iterrows():
        f = str(r["formula"] or "").strip()
        if f and not FORMULA_RE.match(f):
            bad_formulas += 1
        sm = str(r["smiles"] or "").strip()
        if sm:
            mol = Chem.MolFromSmiles(sm)
            if mol is None:
                bad_formulas += 1
            else:
                rdf = rdMolDescriptors.CalcMolFormula(mol)
                if f != rdf and f != rdf.replace("+", "").replace("-", ""):
                    bad_formulas += 1
    dup_def_add = 0
    for (cid, pol), grp in feat_df.groupby(["compound_id", "polarity"]):
        def_a = "[M+H]+" if pol == "Pos" else "[M-H]-"
        sub = grp[grp["adduct"] == def_a]
        if len(sub) >= 2 and (sub["canonical_mz"].max() - sub["canonical_mz"].min()) > 1.0:
            dup_def_add += 1
    if bad_chg or neg_rts or bad_formulas or dup_def_add:
        errors.append(f"Integrity errors: bad_chg={bad_chg}, neg_rts={neg_rts}, bad_form={bad_formulas}, dup_def_add={dup_def_add}")
    print(f"  [INTEGRITY] bad_chg={bad_chg}, neg_rts={neg_rts}, bad_form={bad_formulas}, dup_def_add={dup_def_add}")

    # 7. Strict Core_AHigh & Global Spectral Zero-Artifact Assertions
    n_2023_core = int((core_df["acq_mode"] == "Targeted_CID_2023CSV").sum())
    n_corn_core = int(core_df["containers_list"].str.contains("Corning", na=False).sum())
    n_nan_pur_core = int(core_df["precursor_purity"].isna().sum())
    m_core = core_df.merge(feat_df[["feature_id", "canonical_rt_dionex_min"]], on="feature_id")
    n_offrt_core = int(((m_core["dionex_rt_min"] - m_core["canonical_rt_dionex_min"]).abs() > 0.405).sum())
    n_lowcos_core = int((core_df["cross_plat_ms2_max_cos"].notna() & (core_df["cross_plat_ms2_max_cos"] < 0.30)).sum())
    n_lowsnr_core = int((core_df["ms2_snr"].notna() & (core_df["ms2_snr"] < 5.0)).sum())
    n_rep_conf = int((spec_df["is_primary_representative"].astype(bool) & spec_df["ms2_conflict_flag"].astype(bool)).sum())

    n_rf226_all = n_qe305_core = n_forb_core = n_59_core = n_unver_1pk_core = n_new_1pk_core = 0
    for _, r in spec_df.iterrows():
        pks = json.loads(r["peaks_json"])
        if "Exploris" in str(r["instrument"]):
            if any(226.50 <= m <= 226.92 for m, _ in pks):
                n_rf226_all += 1
    for _, r in core_df.iterrows():
        pks = json.loads(r["peaks_json"])
        pmz = float(r["precursor_mz"])
        if len(pks) < 2:
            if not str(r["spectrum_id"]).startswith("LCAT_E_"):
                n_new_1pk_core += 1
            xcos = r["cross_plat_ms2_max_cos"]
            if pd.isna(xcos) or float(xcos) < 0.70:
                n_unver_1pk_core += 1
        if "QExactive" in str(r["instrument"]) and any(305.090 <= m <= 305.130 for m, _ in pks):
            n_qe305_core += 1
        if sum(1 for m, i in pks if m < 300.0 and i >= 15.0 and not (-0.5 <= m - pmz <= 2.5) and 0.35 <= (m - math.floor(m)) <= 0.85) >= 3:
            n_forb_core += 1
        tot = sum(i for _, i in pks)
        i59 = sum(i for m, i in pks if abs(m - 59.0609) <= 0.02)
        other5 = sum(1 for m, i in pks if abs(m - 59.0609) > 0.02 and not (-0.5 <= m - pmz <= 2.5) and i >= 5.0)
        if tot > 0 and (i59 / tot) >= 0.50 and other5 < 2:
            n_59_core += 1

    if any([n_2023_core, n_corn_core, n_nan_pur_core, n_offrt_core, n_lowcos_core, n_lowsnr_core, n_forb_core, n_59_core, n_unver_1pk_core, n_new_1pk_core, n_rf226_all, n_qe305_core, n_rep_conf]):
        errors.append(
            f"Spectral QC violations: 2023={n_2023_core}, corn={n_corn_core}, nan_pur={n_nan_pur_core}, "
            f"offrt={n_offrt_core}, lowcos={n_lowcos_core}, lowsnr={n_lowsnr_core}, forb={n_forb_core}, "
            f"mp59={n_59_core}, unver_1pk={n_unver_1pk_core}, new_1pk={n_new_1pk_core}, rf226_all={n_rf226_all}, qe305_core={n_qe305_core}, rep_conf={n_rep_conf}"
        )
    n_dup_spec_key = int(spec_df.duplicated(subset=["feature_id", "instrument", "acq_mode", "collision_energy"]).sum())
    if n_dup_spec_key > 0:
        errors.append(f"Duplicate (feature_id, instrument, acq_mode, collision_energy) in spectra: {n_dup_spec_key}")
    print(f"  [SPEC_QC] core={len(core_df)} ext={len(ext_df)} | dup_key={n_dup_spec_key} 2023={n_2023_core} corn={n_corn_core} offrt={n_offrt_core} lowsnr={n_lowsnr_core} forb={n_forb_core} mp59={n_59_core} unver_1pk={n_unver_1pk_core} new_1pk={n_new_1pk_core} rf226={n_rf226_all} qe305={n_qe305_core}")

    # 8. 3-Way Parser Round-Trip + Mandatory v0.2.0 MSP/MGF Headers
    req_mgf_keys = {"version", "quality_grade", "spec_quality", "in_original_paper", "containers", "is_cross_container", "endogenous_status", "action", "library_role"}
    for pol in ("Pos", "Neg"):
        for subset in ("Core_AHigh", "Extended"):
            msp_p = LIBS / f"LipidCAT_{VERSION}_{pol}_{subset}.msp"
            mgf_p = LIBS / f"LipidCAT_{VERSION}_{pol}_{subset}.mgf"
            raw_msp = msp_p.read_text(encoding="utf-8")
            raw_mgf = mgf_p.read_text(encoding="utf-8")
            if "EXCLUDE_CONTAMINANT" in raw_msp or "EXCLUDE_CONTAMINANT" in raw_mgf:
                errors.append(f"{pol}_{subset}: legacy EXCLUDE_CONTAMINANT in exported file!")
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
                errors.append(f"{pol}_{subset}: rt={n_rt} sp={n_sp} gt2={n_gt2} rf226={n_rf} nan={n_nan} uns={n_uns} emp={n_emp} hdr={n_hdr}")
            print(f"  [{'PASS' if ok else 'FAIL'}] {pol}_{subset:10s}: MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} | rt={n_rt} <20mDa={n_sp} >prec+2={n_gt2} rf226={n_rf} nan={n_nan} hdr={n_hdr}")

    qmsp = list(load_from_msp(str(LIBS / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp")))
    print(f"  [PASS] Quarantine_RingingArtifacts.msp: parsed {len(qmsp)} spectra")

    print(f"\nOVERALL {VERSION} SELF-AUDIT: {'ALL PASS' if not errors else 'FAILED -> ' + str(errors)}")
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
