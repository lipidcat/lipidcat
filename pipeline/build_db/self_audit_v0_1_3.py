import os
import re
import json
import math
import sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from matchms.importing import load_from_msp, load_from_mgf
from pyteomics import mgf as pyteomics_mgf

REPO_ROOT = Path(__file__).resolve().parents[2]
REF_DB_ROOT = REPO_ROOT / "ref_db"
TABLES = REF_DB_ROOT / "tables"
LIBS = REF_DB_ROOT / "libraries"
SQLITE_PATH = REF_DB_ROOT / "lipid_cat_v0.1.3.sqlite"
SPLASH_CSV = REPO_ROOT / "processed_data" / "lipid_cat_eppendorf_v1" / "inputs" / "splash_standards_all_adducts.csv"
CURATED_CMP_CSV = REPO_ROOT / "processed_data" / "lipid_cat_eppendorf_v1" / "annotations" / "paper_unique_compounds_33.csv"

VERSION = "v0.1.3"
VALID_ACTIONS = {
    "WARN_QUANT_INTERFERENCE",
    "EXCLUDE_CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE",
}
VALID_ROLES = {"PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED", "CANDIDATE_MS1_POOL"}
EXTENDED_TIERS = {"A_High", "B1_Chimeric", "B2_LowFrag", "B3_UnverifiedPurity_2023CSV", "B4_OffRT"}
RINGING_GHOST_IDS = {"P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130", "P0164"}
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

    # 1. SQLite FK + 6-table parity
    conn = sqlite3.connect(str(SQLITE_PATH))
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    if fk_err:
        errors.append(f"SQLite FK errors: {len(fk_err)}")
    ic = conn.execute("PRAGMA integrity_check;").fetchone()[0]
    if ic != "ok":
        errors.append(f"SQLite integrity_check: {ic}")

    dfs = {}
    for tbl in ["compounds", "features", "spectra", "quarantine_artifacts", "primary_ms2_features", "ms1_candidate_pool"]:
        df = pd.read_parquet(TABLES / f"{tbl}.parquet")
        dfs[tbl] = df
        n_sql = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        n_csv = len(pd.read_csv(TABLES / f"{tbl}.csv", low_memory=False))
        if n_sql != len(df) or n_csv != len(df):
            errors.append(f"{tbl}: SQL={n_sql}, PQ={len(df)}, CSV={n_csv}")
        print(f"  [TABLE] {tbl:22s}: SQL={n_sql:5d}, PQ={len(df):5d}, CSV={n_csv:5d}")
    conn.close()

    comp_df, feat_df, spec_df, quar_df = dfs["compounds"], dfs["features"], dfs["spectra"], dfs["quarantine_artifacts"]
    prim_df, cand_df = dfs["primary_ms2_features"], dfs["ms1_candidate_pool"]
    core_df = spec_df[(spec_df["quality_tier"] == "A_High") & (~spec_df["ms2_conflict_flag"].astype(bool))]
    ext_df = spec_df[spec_df["quality_tier"].isin(EXTENDED_TIERS)]

    # 2. 4-tier recommended_action & zero legacy EXCLUDE_CONTAMINANT
    for nm, df in [("compounds", comp_df), ("features", feat_df), ("spectra", spec_df), ("primary_ms2_features", prim_df), ("ms1_candidate_pool", cand_df)]:
        vals = set(df["recommended_action"].unique())
        if not vals.issubset(VALID_ACTIONS):
            errors.append(f"{nm}: invalid actions {vals - VALID_ACTIONS}")
        if "EXCLUDE_CONTAMINANT" in vals:
            errors.append(f"{nm}: legacy EXCLUDE_CONTAMINANT still present!")
    cmp_act = dict(zip(comp_df["compound_id"], comp_df["recommended_action"]))
    f_act = dict(zip(feat_df["feature_id"], feat_df["recommended_action"]))
    if any(r["recommended_action"] != cmp_act[r["compound_id"]] for _, r in feat_df.iterrows()):
        errors.append("features.recommended_action != compounds.recommended_action")
    if any(r["recommended_action"] != f_act[r["feature_id"]] for _, r in spec_df.iterrows()):
        errors.append("spectra.recommended_action != features.recommended_action")
    n_mimics = int((comp_df["recommended_action"] == "WARN_QUANT_INTERFERENCE").sum())
    if n_mimics < 25:
        errors.append(f"Expected >=25 WARN_QUANT_INTERFERENCE compounds (21 Paper + audit mimics), got {n_mimics}")
    print(f"  [ACTIONS] compounds={comp_df['recommended_action'].value_counts().to_dict()}")

    # 3. Exact Primary MS2 vs MS1 Candidate partition
    if len(prim_df) + len(cand_df) != len(feat_df):
        errors.append(f"Partition mismatch: {len(prim_df)} + {len(cand_df)} != {len(feat_df)}")
    if set(prim_df["feature_id"]) & set(cand_df["feature_id"]):
        errors.append("Overlap between primary_ms2_features and ms1_candidate_pool")
    if set(prim_df["feature_id"]) | set(cand_df["feature_id"]) != set(feat_df["feature_id"]):
        errors.append("Union of primary + candidate != features")
    if not set(feat_df["library_role"].unique()).issubset(VALID_ROLES):
        errors.append("Invalid library_role in features")
    print(f"  [PARTITION] Primary={len(prim_df)} (Core={(feat_df['library_role']=='PRIMARY_MS2_CORE').sum()}, Ext={(feat_df['library_role']=='PRIMARY_MS2_EXTENDED').sum()}) + Candidate={len(cand_df)} == {len(feat_df)}")

    # 4. Zero-leak checks: ghosts, SPLASH M0/M+1/M+2, clean quarantine_artifacts (0 solvent rows!)
    ghost_in_feat = feat_df[feat_df["paper_id"].fillna("").apply(lambda s: any(p in RINGING_GHOST_IDS for p in str(s).split(";")))]
    n_ghost_quar = int((quar_df["artifact_type"] == "bruker_qtof_ringing_ghost").sum())
    n_solv_quar = int(quar_df["artifact_type"].str.contains("solvent", case=False, na=False).sum())
    if len(ghost_in_feat) > 0 or n_ghost_quar != 11:
        errors.append(f"Ghost check failed: in_feat={len(ghost_in_feat)}, in_quar={n_ghost_quar}")
    if n_solv_quar > 0:
        errors.append(f"Solvent overlaps leaked into quarantine_artifacts: {n_solv_quar}")

    sp = pd.read_csv(SPLASH_CSV)
    m0_primary = {
        "[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+", "[M-H2O+H]+",
        "[2M+H]+", "[2M+NH4]+", "[2M+Na]+",
        "[M-H]-", "[M+HCOO]-", "[M-CH3]-", "[2M-H]-", "[M+Cl]-", "[M+CH3COO]-",
    }
    splash_m0_leaks = 0
    splash_iso_leaks = 0
    for _, r in feat_df.iterrows():
        sub = sp[sp["polarity"] == r["polarity"]]
        has_qe = "Thermo_QExactive_HF" in str(r["platforms_list"])
        is_pap = str(r["source_origin"]) == "Paper_268_UBQ"
        for _, sr in sub.iterrows():
            ppm = abs(float(sr["theoretical_mz"]) - float(r["canonical_mz"])) / float(r["canonical_mz"]) * 1e6
            drt = abs(float(sr["avg_rt_dionex_min"]) - float(r["canonical_rt_dionex_min"]))
            if ppm <= 15.0:
                if sr["isotopologue_type"] == "M0" and sr["adduct"] in m0_primary and drt <= 1.0:
                    splash_m0_leaks += 1
                elif (not is_pap) and (not has_qe) and drt <= 0.65:
                    splash_iso_leaks += 1
    if splash_m0_leaks > 0 or splash_iso_leaks > 0:
        errors.append(f"SPLASH leaks: M0={splash_m0_leaks}, M+1/M+2/InSrc(no-QEHF)={splash_iso_leaks}")
    print(f"  [ZERO-LEAK] ghosts_in_feat={len(ghost_in_feat)}, ghosts_quar={n_ghost_quar}, solv_in_quar={n_solv_quar}, splash_m0={splash_m0_leaks}, splash_iso={splash_iso_leaks}")

    # 5. Deduplication, charge, RT >= 0, platforms_list consistency, RDKit formulas & zero Keller formulas
    n_dups = 0
    for pol in ("Pos", "Neg"):
        sub = feat_df[feat_df["polarity"] == pol].reset_index(drop=True)
        mzs = sub["canonical_mz"].values
        rts = sub["canonical_rt_dionex_min"].values
        for i in range(len(sub)):
            for j in range(i + 1, len(sub)):
                if abs(mzs[i] - mzs[j]) / mzs[i] * 1e6 <= 10.0 and abs(rts[i] - rts[j]) <= 0.15:
                    n_dups += 1
    if n_dups > 0:
        errors.append(f"Unmerged exact/near-duplicate feature pairs (<=10ppm & <=0.15m): {n_dups}")

    bad_chg = int((feat_df["charge"] <= 0).sum())
    if bad_chg > 0:
        errors.append(f"Non-positive charge values in features: {bad_chg}")

    neg_rts = 0
    for c in ["canonical_rt_dionex_min", "rt_bruker_min", "rt_qehf_min", "rt_agilent_min", "rt_exploris_min"]:
        neg_rts += int((feat_df[c].dropna() < 0.0).sum())
    if neg_rts > 0:
        errors.append(f"Negative RT values in features: {neg_rts}")

    # platforms_list vs spectra & observed RT columns
    f_plats = dict(zip(feat_df["feature_id"], feat_df["platforms_list"].fillna("").apply(lambda s: set(x for x in str(s).split(";") if x))))
    plat_mismatches = 0
    for fid, grp in spec_df.groupby("feature_id"):
        for inst in grp["instrument"].unique():
            if inst not in f_plats[fid]:
                plat_mismatches += 1
    for _, r in feat_df.iterrows():
        ps = f_plats[r["feature_id"]]
        if len(ps) != int(r["n_platforms_detected"]):
            plat_mismatches += 1
    if plat_mismatches > 0:
        errors.append(f"platforms_list mismatches: {plat_mismatches}")

    # Formula validity (0 unparseable / Keller placeholders) & RDKit SMILES match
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
    if bad_formulas > 0:
        errors.append(f"Unparseable or RDKit-mismatched formulas in compounds: {bad_formulas}")
    if int(comp_df["structural_name"].fillna("").str.contains("Keller", case=False).sum()) > 0:
        errors.append("Keller 2008 name leaked into compounds.structural_name!")

    # Adduct hallucination check: 0 (compound_id, polarity) with >=2 features >1 Da apart both labeled [M+H]+ or [M-H]-
    dup_default_add = 0
    for (cid, pol), grp in feat_df.groupby(["compound_id", "polarity"]):
        def_a = "[M+H]+" if pol == "Pos" else "[M-H]-"
        sub = grp[grp["adduct"] == def_a]
        if len(sub) >= 2 and (sub["canonical_mz"].max() - sub["canonical_mz"].min()) > 1.0:
            dup_default_add += 1
    if dup_default_add > 0:
        errors.append(f"Duplicate default adduct on features >1 Da apart in same compound: {dup_default_add}")
    print(f"  [INTEGRITY] dups={n_dups}, bad_chg={bad_chg}, neg_rts={neg_rts}, plat_mis={plat_mismatches}, bad_form={bad_formulas}, dup_def_add={dup_default_add}")

    # 6. Strict Core_AHigh quality assertions
    n_2023_core = int((core_df["acq_mode"] == "Targeted_CID_2023CSV").sum())
    n_nan_pur_core = int(core_df["precursor_purity"].isna().sum())
    m_core = core_df.merge(feat_df[["feature_id", "canonical_rt_dionex_min"]], on="feature_id")
    n_offrt_core = int(((m_core["dionex_rt_min"] - m_core["canonical_rt_dionex_min"]).abs() > 0.405).sum())
    n_lowcos_core = int((core_df["cross_plat_ms2_max_cos"].notna() & (core_df["cross_plat_ms2_max_cos"] < 0.30)).sum())
    n_lowsnr_core = int((core_df["ms2_snr"].notna() & (core_df["ms2_snr"] < 5.0)).sum())
    n_rep_conf = int((spec_df["is_primary_representative"].astype(bool) & spec_df["ms2_conflict_flag"].astype(bool)).sum())

    n_forb_core = 0
    n_59_core = 0
    n_rf226_all = 0
    for _, r in ext_df.iterrows():
        pks = json.loads(r["peaks_json"])
        if "Exploris" in str(r["instrument"]):
            if any(226.68 <= m <= 226.92 for m, _ in pks):
                n_rf226_all += 1
    for _, r in core_df.iterrows():
        pks = json.loads(r["peaks_json"])
        pmz = float(r["precursor_mz"])
        if sum(1 for m, i in pks if m < 300.0 and i >= 15.0 and not (-0.5 <= m - pmz <= 2.5) and 0.35 <= (m - math.floor(m)) <= 0.85) >= 3:
            n_forb_core += 1
        tot = sum(i for _, i in pks)
        i59 = sum(i for m, i in pks if abs(m - 59.0609) <= 0.02)
        other5 = sum(1 for m, i in pks if abs(m - 59.0609) > 0.02 and not (-0.5 <= m - pmz <= 2.5) and i >= 5.0)
        if tot > 0 and (i59 / tot) >= 0.50 and other5 < 2:
            n_59_core += 1

    if n_2023_core or n_nan_pur_core or n_offrt_core or n_lowcos_core or n_lowsnr_core or n_forb_core or n_59_core or n_rf226_all or n_rep_conf:
        errors.append(
            f"Core quality violations: 2023={n_2023_core}, nan_pur={n_nan_pur_core}, offrt={n_offrt_core}, "
            f"lowcos={n_lowcos_core}, lowsnr={n_lowsnr_core}, forb={n_forb_core}, mp59={n_59_core}, rf226={n_rf226_all}, rep_conf={n_rep_conf}"
        )
    print(f"  [CORE_QC] n={len(core_df)} | 2023={n_2023_core} nan_pur={n_nan_pur_core} offrt={n_offrt_core} lowcos={n_lowcos_core} lowsnr={n_lowsnr_core} forb={n_forb_core} mp59={n_59_core} rf226_ext={n_rf226_all} rep_conf={n_rep_conf}")

    # 7. Homologue strict monotonicity & smooth RT check
    hom_bad = 0
    for sid, grp in comp_df[comp_df["homologue_series_id"] != ""].groupby("homologue_series_id"):
        g = grp.sort_values("rep_mz")
        if len(g) < 3 or not np.all(np.diff(g["canonical_rt_dionex_min"].values) > 0):
            hom_bad += 1
    if hom_bad > 0:
        errors.append(f"Homologue monotonicity violations: {hom_bad}")
    print(f"  [HOMOLOGUES] chains={comp_df[comp_df['homologue_series_id']!='']['homologue_series_id'].nunique()}, bad={hom_bad}")

    # 8. Parser 3-way round-trip + mandatory MGF headers + per-spectrum RT check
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
            exp_n = int(((pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"])).sum()) if subset == "Core_AHigh" else int(pspec["quality_tier"].isin(EXTENDED_TIERS).sum())

            n_rt = n_sp = n_gt2 = n_rf = n_nan = n_uns = n_emp = n_act_bad = n_solv_hdr = 0
            if not (len(msp_s) == len(mgf_s) == len(pyt_s) == exp_n):
                errors.append(f"{pol}_{subset}: count mismatch MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} EXP={exp_n}")
            for ms, mg in zip(msp_s, mgf_s):
                rt_m = float(ms.metadata.get("retention_time"))
                rt_s = float(mg.metadata.get("retention_time"))
                if abs(rt_s - 60.0 * rt_m) >= 0.2: n_rt += 1
                if check_meta_no_nan(ms.metadata) or check_meta_no_nan(mg.metadata): n_nan += 1
                act_mg = str(mg.metadata.get("action", "")).strip()
                if act_mg not in VALID_ACTIONS: n_act_bad += 1
                if "solvent_overlap" not in mg.metadata: n_solv_hdr += 1
                pmz = float(ms.metadata.get("precursor_mz"))
                mzs = ms.peaks.mz
                if len(mzs) == 0:
                    n_emp += 1; continue
                if np.any(np.diff(mzs) <= 0): n_uns += 1
                if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020): n_sp += 1
                if np.any(mzs > pmz + 2.001): n_gt2 += 1
                if "Exploris" in str(ms.metadata.get("instrument", "")) and np.any((mzs >= 226.68) & (mzs <= 226.92)): n_rf += 1
            ok = (n_rt == n_sp == n_gt2 == n_rf == n_nan == n_uns == n_emp == n_act_bad == n_solv_hdr == 0)
            if not ok:
                errors.append(f"{pol}_{subset}: rt={n_rt} sp={n_sp} gt2={n_gt2} rf={n_rf} nan={n_nan} uns={n_uns} emp={n_emp} act_bad={n_act_bad} solv_hdr={n_solv_hdr}")
            print(f"  [{'PASS' if ok else 'FAIL'}] {pol}_{subset:10s}: MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} | rt={n_rt} <20mDa={n_sp} >prec+2={n_gt2} rf226={n_rf} nan={n_nan} act_bad={n_act_bad}")

    qmsp = list(load_from_msp(str(LIBS / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp")))
    print(f"  [PASS] Quarantine_RingingArtifacts.msp: parsed {len(qmsp)} spectra")

    print(f"\nOVERALL {VERSION} SELF-AUDIT: {'ALL PASS' if not errors else 'FAILED -> ' + str(errors)}")
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
