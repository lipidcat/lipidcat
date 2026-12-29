import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os
import sqlite3
import numpy as np
import pandas as pd
from matchms.importing import load_from_msp, load_from_mgf
from pyteomics import mgf as pyteomics_mgf

V012_ROOT = str(_REPO_ROOT / "ref_db/v0.1.2")
TABLES = os.path.join(V012_ROOT, "tables")
LIBS = os.path.join(V012_ROOT, "libraries")
SQLITE_PATH = os.path.join(V012_ROOT, "lipid_cat_v0.1.2.sqlite")
SPLASH_CSV = str(_REPO_ROOT / "ref_db/v0.1.0/inputs/splash_standards_all_adducts.csv")

VALID_ACTIONS = {
    "WARN_QUANT_INTERFERENCE",
    "EXCLUDE_CONFIRMED_EXOGENOUS",
    "EXCLUDE_UNANNOTATED_LEACHABLE",
}
VALID_ROLES = {"PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED", "CANDIDATE_MS1_POOL"}
RINGING_GHOST_IDS = {"P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130", "P0164"}
BAD_LITERALS = {"nan", "none", "null"}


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
    print("=== LipidCAT v0.1.2 Self-Audit ===", flush=True)

    conn = sqlite3.connect(SQLITE_PATH)
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    if fk_err:
        errors.append(f"SQLite FK errors: {len(fk_err)}")

    dfs = {}
    for tbl in ["compounds", "features", "spectra", "quarantine_artifacts", "primary_ms2_features", "ms1_candidate_pool"]:
        df = pd.read_parquet(os.path.join(TABLES, f"{tbl}.parquet"))
        dfs[tbl] = df
        n_sql = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        n_csv = len(pd.read_csv(os.path.join(TABLES, f"{tbl}.csv"), low_memory=False))
        if n_sql != len(df) or n_csv != len(df):
            errors.append(f"{tbl}: SQL={n_sql}, PQ={len(df)}, CSV={n_csv}")
        print(f"  [TABLE] {tbl:22s}: SQL={n_sql:5d}, PQ={len(df):5d}, CSV={n_csv:5d}")
    conn.close()

    comp_df, feat_df, spec_df, quar_df = dfs["compounds"], dfs["features"], dfs["spectra"], dfs["quarantine_artifacts"]
    prim_df, cand_df = dfs["primary_ms2_features"], dfs["ms1_candidate_pool"]

    # Standard #1: Exact 3-tier action labels, 0 generic EXCLUDE_CONTAMINANT
    for nm, df in [("compounds", comp_df), ("features", feat_df), ("spectra", spec_df), ("primary_ms2_features", prim_df), ("ms1_candidate_pool", cand_df)]:
        vals = set(df["recommended_action"].unique())
        if not vals.issubset(VALID_ACTIONS):
            errors.append(f"{nm}: invalid actions {vals - VALID_ACTIONS}")
        if "EXCLUDE_CONTAMINANT" in vals:
            errors.append(f"{nm}: generic EXCLUDE_CONTAMINANT still present!")
    # Cross-table action consistency
    cmp_act = dict(zip(comp_df["compound_id"], comp_df["recommended_action"]))
    f_act = dict(zip(feat_df["feature_id"], feat_df["recommended_action"]))
    if any(r["recommended_action"] != cmp_act[r["compound_id"]] for _, r in feat_df.iterrows()):
        errors.append("features.recommended_action != compounds.recommended_action")
    if any(r["recommended_action"] != f_act[r["feature_id"]] for _, r in spec_df.iterrows()):
        errors.append("spectra.recommended_action != features.recommended_action")
    if int((comp_df["recommended_action"] == "WARN_QUANT_INTERFERENCE").sum()) != 21:
        errors.append("Expected exactly 21 WARN_QUANT_INTERFERENCE compounds")
    print(f"  [ACTIONS] compounds={comp_df['recommended_action'].value_counts().to_dict()} (0 EXCLUDE_CONTAMINANT)")

    # Standard #2: Exact partition Primary MS2 vs MS1 Candidate Pool
    if len(prim_df) + len(cand_df) != len(feat_df):
        errors.append(f"Partition mismatch: {len(prim_df)} + {len(cand_df)} != {len(feat_df)}")
    if set(prim_df["feature_id"]) & set(cand_df["feature_id"]):
        errors.append("Overlap between primary_ms2_features and ms1_candidate_pool")
    if set(prim_df["feature_id"]) | set(cand_df["feature_id"]) != set(feat_df["feature_id"]):
        errors.append("Union of primary + candidate != features")
    if not set(feat_df["library_role"].unique()).issubset(VALID_ROLES):
        errors.append("Invalid library_role in features")
    if not set(cand_df["candidate_substatus"].unique()).issubset({"MS1_Only", "C_LowSignal_Only"}):
        errors.append(f"Invalid candidate_substatus: {cand_df['candidate_substatus'].unique()}")
    print(f"  [PARTITION] Primary={len(prim_df)} (Core={(feat_df['library_role']=='PRIMARY_MS2_CORE').sum()}, Ext={(feat_df['library_role']=='PRIMARY_MS2_EXTENDED').sum()}) + Candidate={len(cand_df)} ({cand_df['candidate_substatus'].value_counts().to_dict()}) == {len(feat_df)}")

    # Zero-leak checks
    ghost_in_feat = feat_df[feat_df["paper_id"].isin(RINGING_GHOST_IDS)]
    n_ghost_quar = int((quar_df["artifact_type"] == "bruker_qtof_ringing_ghost").sum())
    sp = pd.read_csv(SPLASH_CSV)
    splash_leaks = 0
    for _, r in feat_df.iterrows():
        sub = sp[sp["polarity"] == r["polarity"]]
        m = (np.abs(sub["theoretical_mz"] - r["canonical_mz"]) / r["canonical_mz"] * 1e6 <= 15.0) & (np.abs(sub["avg_rt_dionex_min"] - r["canonical_rt_dionex_min"]) <= 1.0)
        if m.any():
            splash_leaks += 1
    if len(ghost_in_feat) > 0 or n_ghost_quar != 11 or splash_leaks > 0:
        errors.append(f"Zero-leak failed: ghosts={len(ghost_in_feat)}, quar={n_ghost_quar}, splash={splash_leaks}")
    print(f"  [ZERO-LEAK] ghosts_in_feat=0, ghosts_quar={n_ghost_quar}, splash_leaks={splash_leaks}")

    # Parser round-trip + zero EXCLUDE_CONTAMINANT in MSP/MGF
    for pol in ("Pos", "Neg"):
        for subset in ("Core_AHigh", "Extended"):
            msp_p = os.path.join(LIBS, f"LipidCAT_v0.1.2_{pol}_{subset}.msp")
            mgf_p = os.path.join(LIBS, f"LipidCAT_v0.1.2_{pol}_{subset}.mgf")
            raw_msp = open(msp_p, encoding="utf-8").read()
            raw_mgf = open(mgf_p, encoding="utf-8").read()
            if "EXCLUDE_CONTAMINANT" in raw_msp or "EXCLUDE_CONTAMINANT" in raw_mgf:
                errors.append(f"{pol}_{subset}: generic EXCLUDE_CONTAMINANT found in exported file!")
            if "VERSION=v0.1.2" not in raw_msp or "VERSION=v0.1.2" not in raw_mgf:
                errors.append(f"{pol}_{subset}: missing VERSION=v0.1.2!")

            msp_s = list(load_from_msp(msp_p))
            mgf_s = list(load_from_mgf(mgf_p))
            pyt_s = list(pyteomics_mgf.read(mgf_p))

            pspec = spec_df[spec_df["polarity"] == pol]
            exp_n = int(((pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"])).sum()) if subset == "Core_AHigh" else int(pspec["quality_tier"].isin(["A_High", "B1_Chimeric", "B2_LowFrag"]).sum())

            n_rt = n_sp = n_gt2 = n_rf = n_nan = n_uns = n_emp = n_act_bad = 0
            if not (len(msp_s) == len(mgf_s) == len(pyt_s) == exp_n):
                errors.append(f"{pol}_{subset}: count mismatch MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} EXP={exp_n}")
            for ms, mg in zip(msp_s, mgf_s):
                rt_m = float(ms.metadata.get("retention_time"))
                rt_s = float(mg.metadata.get("retention_time"))
                if abs(rt_s - 60.0 * rt_m) >= 0.2: n_rt += 1
                if check_meta_no_nan(ms.metadata) or check_meta_no_nan(mg.metadata): n_nan += 1
                act_mg = str(mg.metadata.get("action", "")).strip()
                if act_mg not in VALID_ACTIONS: n_act_bad += 1
                pmz = float(ms.metadata.get("precursor_mz"))
                mzs = ms.peaks.mz
                if len(mzs) == 0:
                    n_emp += 1; continue
                if np.any(np.diff(mzs) <= 0): n_uns += 1
                if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020): n_sp += 1
                if np.any(mzs > pmz + 2.001): n_gt2 += 1
                if "Exploris" in str(ms.metadata.get("instrument", "")) and np.any((mzs >= 226.75) & (mzs <= 226.84)): n_rf += 1
            ok = (n_rt == n_sp == n_gt2 == n_rf == n_nan == n_uns == n_emp == n_act_bad == 0)
            if not ok:
                errors.append(f"{pol}_{subset}: rt={n_rt} sp={n_sp} gt2={n_gt2} rf={n_rf} nan={n_nan} uns={n_uns} emp={n_emp} act_bad={n_act_bad}")
            print(f"  [{'PASS' if ok else 'FAIL'}] {pol}_{subset:10s}: MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} | rt={n_rt} <20mDa={n_sp} >prec+2={n_gt2} rf226={n_rf} nan={n_nan} act_bad={n_act_bad}")

    qmsp = list(load_from_msp(os.path.join(LIBS, "LipidCAT_v0.1.2_Quarantine_RingingArtifacts.msp")))
    print(f"  [PASS] Quarantine_RingingArtifacts.msp: parsed {len(qmsp)} spectra")

    print(f"\nOVERALL v0.1.2 SELF-AUDIT: {'ALL PASS' if not errors else 'FAILED -> ' + str(errors)}")
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
