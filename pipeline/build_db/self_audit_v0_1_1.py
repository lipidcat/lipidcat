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

V011_ROOT = str(_REPO_ROOT / "ref_db/v0.1.1")
TABLES = os.path.join(V011_ROOT, "tables")
LIBS = os.path.join(V011_ROOT, "libraries")
SQLITE_PATH = os.path.join(V011_ROOT, "lipid_cat_v0.1.1.sqlite")
SPLASH_CSV = str(_REPO_ROOT / "ref_db/v0.1.0/inputs/splash_standards_all_adducts.csv")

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
    print("=== LipidCAT v0.1.1 Self-Audit ===", flush=True)

    conn = sqlite3.connect(SQLITE_PATH)
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    if fk_err:
        errors.append(f"SQLite FK errors: {len(fk_err)}")

    comp_df = pd.read_parquet(os.path.join(TABLES, "compounds.parquet"))
    feat_df = pd.read_parquet(os.path.join(TABLES, "features.parquet"))
    spec_df = pd.read_parquet(os.path.join(TABLES, "spectra.parquet"))
    quar_df = pd.read_parquet(os.path.join(TABLES, "quarantine_artifacts.parquet"))

    for tbl, df in [("compounds", comp_df), ("features", feat_df), ("spectra", spec_df), ("quarantine_artifacts", quar_df)]:
        n_sql = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        n_csv = len(pd.read_csv(os.path.join(TABLES, f"{tbl}.csv"), low_memory=False))
        if n_sql != len(df) or n_csv != len(df):
            errors.append(f"{tbl}: SQL={n_sql}, PQ={len(df)}, CSV={n_csv}")
        print(f"  [TABLE] {tbl:22s}: SQL={n_sql:5d}, PQ={len(df):5d}, CSV={n_csv:5d}")
    conn.close()

    # Check Fix #1: P0151;P0156 merged cleanly
    if "LCAT_E_NEG_0014" in set(feat_df["feature_id"]):
        errors.append("LCAT_E_NEG_0014 still present in features")
    if "LCAT_E_CMP_0141" in set(comp_df["compound_id"]):
        errors.append("LCAT_E_CMP_0141 still present in compounds")
    r8 = feat_df[feat_df["feature_id"] == "LCAT_E_NEG_0008"].iloc[0]
    if r8["paper_id"] != "P0151;P0156":
        errors.append(f"LCAT_E_NEG_0008 paper_id={r8['paper_id']} != P0151;P0156")
    dup_spec = spec_df.duplicated(subset=["feature_id", "instrument", "acq_mode", "collision_energy"]).sum()
    if dup_spec > 0:
        errors.append(f"Duplicate (feature_id, inst, acq_mode, ce) in spectra: {dup_spec}")
    print(f"  [FIX1] LCAT_E_NEG_0008 paper_id={r8['paper_id']}, n_spectra={r8['n_spectra_total']} (A_High={r8['n_spectra_AHigh']}), dup_spec_keys={dup_spec}")

    # Check Fix #2: canonical_mz exported on all spectra & specifically NEG_0013/0022/0031
    feat_mz = dict(zip(feat_df["feature_id"], feat_df["canonical_mz"]))
    mz_mismatch = sum(abs(float(r["precursor_mz"]) - float(feat_mz[r["feature_id"]])) > 1e-4 for _, r in spec_df.iterrows())
    if mz_mismatch > 0:
        errors.append(f"spectra.precursor_mz != features.canonical_mz on {mz_mismatch} rows")
    for fid in ["LCAT_E_NEG_0013", "LCAT_E_NEG_0022", "LCAT_E_NEG_0031"]:
        sub = spec_df[(spec_df["feature_id"] == fid) & (spec_df["instrument"] == "Thermo_Exploris240")]
        for _, r in sub.iterrows():
            assert abs(float(r["precursor_mz"]) - float(feat_mz[fid])) < 1e-5
            assert abs(float(r["obs_prec_mz"]) - float(r["precursor_mz"])) > 0.001  # confirms raw obs_prec_mz preserved!
    print(f"  [FIX2] spectra.precursor_mz == canonical_mz mismatches={mz_mismatch}; Exploris NEG_0013/0022/0031 verified!")

    # Zero-leak checks
    ghost_in_feat = feat_df[feat_df["paper_id"].isin(RINGING_GHOST_IDS)]
    n_ghost_quar = int((quar_df["artifact_type"] == "bruker_qtof_ringing_ghost").sum())
    if len(ghost_in_feat) > 0 or n_ghost_quar != 11:
        errors.append(f"Ghost check failed: in_feat={len(ghost_in_feat)}, in_quar={n_ghost_quar}")

    sp = pd.read_csv(SPLASH_CSV)
    splash_leaks = 0
    for _, r in feat_df.iterrows():
        sub = sp[sp["polarity"] == r["polarity"]]
        m = (np.abs(sub["theoretical_mz"] - r["canonical_mz"]) / r["canonical_mz"] * 1e6 <= 15.0) & (np.abs(sub["avg_rt_dionex_min"] - r["canonical_rt_dionex_min"]) <= 1.0)
        if m.any():
            splash_leaks += 1
    if splash_leaks > 0:
        errors.append(f"SPLASH leaks: {splash_leaks}")

    n_mimics = int(comp_df["is_endogenous_lipid_mimic"].sum())
    bad_mimic = int(((comp_df["is_endogenous_lipid_mimic"]) & (comp_df["recommended_action"] != "WARN_QUANT_INTERFERENCE")).sum())
    if n_mimics != 21 or bad_mimic > 0:
        errors.append(f"Mimics check failed: n={n_mimics}, bad={bad_mimic}")

    # Homologues
    hom_bad = 0
    for sid, grp in comp_df[comp_df["homologue_series_id"] != ""].groupby("homologue_series_id"):
        g = grp.sort_values("rep_mz")
        if len(g) < 3 or not np.all(np.diff(g["canonical_rt_dionex_min"].values) > 0):
            hom_bad += 1
    if hom_bad > 0:
        errors.append(f"Bad homologue chains: {hom_bad}")
    print(f"  [ZERO-LEAK] ghosts_in_feat={len(ghost_in_feat)}, ghosts_quar={n_ghost_quar}, splash_leaks={splash_leaks}, mimics={n_mimics}/21, bad_homologues={hom_bad}")

    # Parser round-trip: matchms MSP + matchms MGF + pyteomics MGF
    for pol in ("Pos", "Neg"):
        for subset in ("Core_AHigh", "Extended"):
            msp_p = os.path.join(LIBS, f"LipidCAT_v0.1.1_{pol}_{subset}.msp")
            mgf_p = os.path.join(LIBS, f"LipidCAT_v0.1.1_{pol}_{subset}.mgf")
            msp_s = list(load_from_msp(msp_p))
            mgf_s = list(load_from_mgf(mgf_p))
            pyt_s = list(pyteomics_mgf.read(mgf_p))

            pspec = spec_df[spec_df["polarity"] == pol]
            exp_n = int(((pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"])).sum()) if subset == "Core_AHigh" else int(pspec["quality_tier"].isin(["A_High", "B1_Chimeric", "B2_LowFrag"]).sum())

            n_rt = n_sp = n_gt2 = n_rf = n_nan = n_uns = n_emp = n_pmz = 0
            if not (len(msp_s) == len(mgf_s) == len(pyt_s) == exp_n):
                errors.append(f"{pol}_{subset}: count mismatch MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} EXP={exp_n}")
            for ms, mg in zip(msp_s, mgf_s):
                rt_m = float(ms.metadata.get("retention_time"))
                rt_s = float(mg.metadata.get("retention_time"))
                if abs(rt_s - 60.0 * rt_m) >= 0.2: n_rt += 1
                if check_meta_no_nan(ms.metadata) or check_meta_no_nan(mg.metadata): n_nan += 1
                pmz_m = float(ms.metadata.get("precursor_mz"))
                pmz_g = float(mg.metadata.get("precursor_mz"))
                if abs(pmz_m - pmz_g) > 1e-4: n_pmz += 1
                mzs = ms.peaks.mz
                if len(mzs) == 0:
                    n_emp += 1; continue
                if np.any(np.diff(mzs) <= 0): n_uns += 1
                if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020): n_sp += 1
                if np.any(mzs > pmz_m + 2.001): n_gt2 += 1
                if "Exploris" in str(ms.metadata.get("instrument", "")) and np.any((mzs >= 226.75) & (mzs <= 226.84)): n_rf += 1
            ok = (n_rt == n_sp == n_gt2 == n_rf == n_nan == n_uns == n_emp == n_pmz == 0)
            if not ok:
                errors.append(f"{pol}_{subset}: rt={n_rt} sp={n_sp} gt2={n_gt2} rf={n_rf} nan={n_nan} uns={n_uns} emp={n_emp} pmz={n_pmz}")
            print(f"  [{'PASS' if ok else 'FAIL'}] {pol}_{subset:10s}: MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} (exp={exp_n}) | rt={n_rt} <20mDa={n_sp} >prec+2={n_gt2} rf226={n_rf} nan={n_nan}")

    qmsp = list(load_from_msp(os.path.join(LIBS, "LipidCAT_v0.1.1_Quarantine_RingingArtifacts.msp")))
    print(f"  [PASS] Quarantine_RingingArtifacts.msp: parsed {len(qmsp)} spectra")

    print(f"\nOVERALL v0.1.1 SELF-AUDIT: {'ALL PASS' if not errors else 'FAILED -> ' + str(errors)}")
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
