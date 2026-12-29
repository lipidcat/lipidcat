import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os
import json
import sqlite3
import numpy as np
import pandas as pd
from matchms.importing import load_from_msp, load_from_mgf
from pyteomics import mgf as pyteomics_mgf

V1_ROOT = str(_REPO_ROOT / "processed_data/lipid_cat_eppendorf_v1")
TABLES_DIR = os.path.join(V1_ROOT, "tables")
LIBS_DIR = os.path.join(V1_ROOT, "libraries")
SQLITE_PATH = os.path.join(V1_ROOT, "lipid_cat_eppendorf_v1.sqlite")
SPLASH_CSV = os.path.join(V1_ROOT, "inputs", "splash_standards_all_adducts.csv")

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
    print("=== LipidCAT Eppendorf v1 Self-Audit ===", flush=True)

    # 1. SQLite relational & FK integrity
    conn = sqlite3.connect(SQLITE_PATH)
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    if fk_err:
        errors.append(f"SQLite FK errors: {len(fk_err)}")
    comp_df = pd.read_parquet(os.path.join(TABLES_DIR, "compounds.parquet"))
    feat_df = pd.read_parquet(os.path.join(TABLES_DIR, "features.parquet"))
    spec_df = pd.read_parquet(os.path.join(TABLES_DIR, "spectra.parquet"))
    quar_df = pd.read_parquet(os.path.join(TABLES_DIR, "quarantine_artifacts.parquet"))
    for tbl, df in [("compounds", comp_df), ("features", feat_df), ("spectra", spec_df), ("quarantine_artifacts", quar_df)]:
        n_sql = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        n_csv = len(pd.read_csv(os.path.join(TABLES_DIR, f"{tbl}.csv"), low_memory=False))
        if n_sql != len(df) or n_csv != len(df):
            errors.append(f"{tbl}: SQL={n_sql}, PQ={len(df)}, CSV={n_csv}")
        print(f"  [TABLE] {tbl:22s}: SQL={n_sql:5d}, PQ={len(df):5d}, CSV={n_csv:5d}")
    conn.close()

    # 2. Zero-leak checks: 11 ringing ghosts, SPLASH, 21 NAH/FA mimics
    ghost_in_feat = feat_df[feat_df["paper_id"].isin(RINGING_GHOST_IDS)]
    if len(ghost_in_feat) > 0:
        errors.append(f"Ringing ghost leak in features: {len(ghost_in_feat)}")
    n_ghost_quar = int((quar_df["artifact_type"] == "bruker_qtof_ringing_ghost").sum())
    if n_ghost_quar != 11:
        errors.append(f"Expected 11 ringing ghosts in quarantine_artifacts, got {n_ghost_quar}")
    print(f"  [GHOSTS] In features={len(ghost_in_feat)} (expected 0), in quarantine={n_ghost_quar} (expected 11)")

    # Paper 257 real UBQ coverage
    paper_pos_n = int(((feat_df["source_origin"] == "Paper_268_UBQ") & (feat_df["polarity"] == "Pos")).sum())
    paper_neg_n = int(((feat_df["source_origin"] == "Paper_268_UBQ") & (feat_df["polarity"] == "Neg")).sum())
    print(f"  [PAPER257] Pos={paper_pos_n}/194, Neg={paper_neg_n}/63")
    if paper_pos_n != 194 or paper_neg_n != 63:
        errors.append(f"Paper 257 coverage mismatch: Pos={paper_pos_n}, Neg={paper_neg_n}")

    # Endogenous mimics
    n_mimic_cmp = int(comp_df["is_endogenous_lipid_mimic"].sum())
    bad_mimic_act = int(((comp_df["is_endogenous_lipid_mimic"]) & (comp_df["recommended_action"] != "WARN_QUANT_INTERFERENCE")).sum())
    print(f"  [MIMICS] Endogenous lipid mimic compounds={n_mimic_cmp} (expected >=21), wrong_action={bad_mimic_act}")
    if n_mimic_cmp < 21 or bad_mimic_act > 0:
        errors.append(f"Endogenous mimics check failed: n={n_mimic_cmp}, bad_action={bad_mimic_act}")

    # Homologue >=3 members & strictly monotonic RT
    hom_bad = 0
    for sid, grp in comp_df[comp_df["homologue_series_id"] != ""].groupby("homologue_series_id"):
        g = grp.sort_values("rep_mz")
        rts = g["canonical_rt_dionex_min"].values
        if len(g) < 3 or not np.all(np.diff(rts) > 0):
            hom_bad += 1
    print(f"  [HOMOLOGUES] Chains={comp_df[comp_df['homologue_series_id']!='']['homologue_series_id'].nunique()}, bad_chains={hom_bad}")
    if hom_bad > 0:
        errors.append(f"Homologue chain violations: {hom_bad}")

    # 3. Parser round-trip: matchms MSP + matchms MGF + pyteomics MGF
    for pol in ("Pos", "Neg"):
        for subset in ("Core_AHigh", "Extended"):
            msp_p = os.path.join(LIBS_DIR, f"LipidCAT_Eppendorf_v1_{pol}_{subset}.msp")
            mgf_p = os.path.join(LIBS_DIR, f"LipidCAT_Eppendorf_v1_{pol}_{subset}.mgf")
            msp_specs = list(load_from_msp(msp_p))
            mgf_specs = list(load_from_mgf(mgf_p))
            pyt_specs = list(pyteomics_mgf.read(mgf_p))

            pspec = spec_df[spec_df["polarity"] == pol]
            if subset == "Core_AHigh":
                exp_n = int(((pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"])).sum())
            else:
                exp_n = int(pspec["quality_tier"].isin(["A_High", "B1_Chimeric", "B2_LowFrag"]).sum())

            n_rt_bad = 0
            n_split = 0
            n_gt2 = 0
            n_rf226 = 0
            n_nan_meta = 0
            n_unsorted = 0
            n_empty = 0

            if not (len(msp_specs) == len(mgf_specs) == len(pyt_specs) == exp_n):
                errors.append(f"{pol}_{subset}: count mismatch MSP={len(msp_specs)}, MGF={len(mgf_specs)}, PYT={len(pyt_specs)}, EXP={exp_n}")

            for ms, mg in zip(msp_specs, mgf_specs):
                rt_m = float(ms.metadata.get("retention_time"))
                rt_s = float(mg.metadata.get("retention_time"))
                if abs(rt_s - 60.0 * rt_m) >= 0.2:
                    n_rt_bad += 1
                if check_meta_no_nan(ms.metadata) or check_meta_no_nan(mg.metadata):
                    n_nan_meta += 1
                pmz = float(ms.metadata.get("precursor_mz"))
                mzs = ms.peaks.mz
                if len(mzs) == 0:
                    n_empty += 1
                    continue
                if np.any(np.diff(mzs) <= 0):
                    n_unsorted += 1
                if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
                    n_split += 1
                if np.any(mzs > pmz + 2.001):
                    n_gt2 += 1
                if "Exploris" in str(ms.metadata.get("instrument", "")) and np.any((mzs >= 226.75) & (mzs <= 226.84)):
                    n_rf226 += 1

            ok = (n_rt_bad == n_split == n_gt2 == n_rf226 == n_nan_meta == n_unsorted == n_empty == 0)
            if not ok:
                errors.append(f"{pol}_{subset}: rt_bad={n_rt_bad}, split={n_split}, gt2={n_gt2}, rf226={n_rf226}, nan={n_nan_meta}, unsorted={n_unsorted}, empty={n_empty}")
            print(f"  [{'PASS' if ok else 'FAIL'}] {pol}_{subset:10s}: MSP={len(msp_specs)} MGF={len(mgf_specs)} PYT={len(pyt_specs)} (exp={exp_n}) | rt_bad={n_rt_bad} <20mDa={n_split} >prec+2={n_gt2} rf226={n_rf226} nan={n_nan_meta}")

    # Quarantine MSP parse check
    qmsp = os.path.join(LIBS_DIR, "LipidCAT_Eppendorf_v1_Quarantine_RingingArtifacts.msp")
    q_loaded = list(load_from_msp(qmsp))
    print(f"  [PASS] Quarantine_RingingArtifacts.msp: parsed {len(q_loaded)} spectra cleanly")

    print(f"\nOVERALL v1 SELF-AUDIT: {'ALL PASS' if not errors else 'FAILED -> ' + str(errors)}")
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
