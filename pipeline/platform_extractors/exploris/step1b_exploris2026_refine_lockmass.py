import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import json
import time
import numpy as np
import pandas as pd

sys.path.insert(0, str(_REPO_ROOT / "pipeline/readers"))
from thermo_exploris_raw_helper import open_raw, get_centroid_arrays

OUT_ROOT = str(_REPO_ROOT / "processed_data/exploration/04_v020_multicontainer/exploris_fisher_axygen")
STEP1_DIR = os.path.join(OUT_ROOT, "step1_lockmass")
QC_PATH = os.path.join(OUT_ROOT, "exploris_2026_lockmass_all168_qc.csv")


def extract_calibrated_ref_peaks(raw_path, delta_ppm):
    """Extract calibrated MS1 reference peaks (m/z, rt, int) from a FullRange 120K/90K file with >=19 direct anchors."""
    raw = open_raw(raw_path)
    try:
        hdr = raw.RunHeaderEx
        n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
        stride = max(1, (n2 - n1) // 260)
        bins = {}
        for s in range(n1, n2 + 1, stride):
            rt = float(raw.RetentionTimeFromScanNumber(s))
            if rt < 0.8 or rt > 29.5:
                continue
            mzs, ints = get_centroid_arrays(raw, s)
            if len(mzs) == 0:
                continue
            mask = ints >= 4e4
            if not np.any(mask):
                continue
            cmzs = mzs[mask] / (1.0 + delta_ppm * 1e-6)
            cints = ints[mask]
            for m, iv in zip(cmzs, cints):
                key = (int(round(m * 10.0)), int(rt))
                if key not in bins or iv > bins[key][2]:
                    bins[key] = (float(m), rt, float(iv))
        return list(bins.values())
    finally:
        raw.Dispose()


def measure_empirical_shift(raw_path, ref_peaks, mz_lo, mz_hi, max_refs=100):
    sub_ref = sorted(
        [p for p in ref_peaks if (mz_lo + 1.0) <= p[0] <= (mz_hi - 1.0)],
        key=lambda x: x[2],
        reverse=True
    )[:max_refs]
    if not sub_ref:
        return 0, np.nan, np.nan

    raw = open_raw(raw_path)
    try:
        hdr = raw.RunHeaderEx
        n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
        ms1_s = [s for s in range(n1, n2 + 1) if " ms " in raw.GetScanEventStringForScanNumber(s)]
        if not ms1_s:
            return 0, np.nan, np.nan
        stride = max(1, len(ms1_s) // 250)
        best = {i: (0.0, np.nan) for i in range(len(sub_ref))}
        for idx in range(0, len(ms1_s), stride):
            s = ms1_s[idx]
            rt = float(raw.RetentionTimeFromScanNumber(s))
            mzs, ints = get_centroid_arrays(raw, s)
            if len(mzs) == 0:
                continue
            for i, (rmz, rrt, rint) in enumerate(sub_ref):
                if abs(rt - rrt) > 0.65:
                    continue
                tol = rmz * 35e-6
                lo = np.searchsorted(mzs, rmz - tol)
                hi = np.searchsorted(mzs, rmz + tol)
                if lo < hi:
                    bi = int(np.argmax(ints[lo:hi]))
                    iv = float(ints[lo + bi])
                    if iv > best[i][0]:
                        best[i] = (iv, (float(mzs[lo + bi]) - rmz) / rmz * 1e6)
        ppms = np.array([v[1] for v in best.values() if v[0] >= 1.5e4 and not np.isnan(v[1])], dtype=np.float64)
        if len(ppms) == 0:
            return 0, np.nan, np.nan
        # Largest consensus cluster within +/- 4.0 ppm
        best_mask = None
        best_cnt = -1
        for c in ppms:
            m = np.abs(ppms - c) <= 4.0
            cnt = int(m.sum())
            if cnt > best_cnt:
                best_cnt = cnt
                best_mask = m
        med0 = float(np.median(ppms[best_mask]))
        inliers = ppms[np.abs(ppms - med0) <= 4.0]
        med = float(np.median(inliers))
        mad = float(np.median(np.abs(inliers - med)))
        return int(len(inliers)), round(med, 4), round(mad, 4)
    finally:
        raw.Dispose()


def inspect_hcd_method_details(raw_path):
    raw = open_raw(raw_path)
    lines = []
    try:
        for mi in range(int(raw.InstrumentMethodsCount)):
            txt = str(raw.GetInstrumentMethod(mi) or "")
            for ln in txt.splitlines():
                if any(k in ln.lower() for k in ["hcd", "collision", "stepped", "orbitrap resolution", "first mass"]):
                    lines.append(f"[M{mi}] {ln.strip()}")
    finally:
        raw.Dispose()
    return lines


def main():
    t0 = time.time()
    qc = pd.read_csv(QC_PATH)

    # Check exact HCD method lines on 1 Fisher MS2 file
    sample_m2 = qc[qc["mode"] == "MS2"].iloc[0]["filepath"]
    hcd_lines = inspect_hcd_method_details(sample_m2)
    print("=== InstrumentMethod HCD/Resolution lines (sample MS2) ===")
    for ln in hcd_lines[:25]:
        print(" ", ln)

    # Build calibrated FullRange 150-1500 reference libraries (all have >=19 direct IUPAC anchors!)
    f_ref_row = qc[qc["filename"] == "Pos_Fisher-BX_MS1_Res120K-VarRes_FullRange_Rep01_20260422.raw"].iloc[0]
    a_ref_row = qc[qc["filename"] == "Pos_Axygen-BX_MS1_Res120K-1uL-VarRes_FullRange_Rep01_20260426.raw"].iloc[0]
    b_ref_row = qc[qc["filename"] == "Pos_Blank-CheviD_MS1_Res90K_FullRange_Rep01_20260422.raw"].iloc[0]

    print("\nBuilding calibrated MS1 reference peak sets...", flush=True)
    fisher_ref = extract_calibrated_ref_peaks(f_ref_row["filepath"], float(f_ref_row["delta_ppm_file"]))
    axygen_ref = extract_calibrated_ref_peaks(a_ref_row["filepath"], float(a_ref_row["delta_ppm_file"]))
    blank_ref_250 = extract_calibrated_ref_peaks(b_ref_row["filepath"], float(b_ref_row["delta_ppm_file"]))
    # Blank-CheviD FullRange starts at m/z 250; combine with Fisher 150-250 peaks to cover mz150-250 ambient/solvent background
    blank_ref_full = blank_ref_250 + [p for p in fisher_ref if p[0] < 252.0]
    print(f"  Fisher={len(fisher_ref)} | Axygen={len(axygen_ref)} | Blank={len(blank_ref_full)} (250+:{len(blank_ref_250)})", flush=True)

    # 1. Validate empirical cross-file estimator on 12 direct-anchored MS2 files across both states & containers
    val_rows = []
    direct_m2 = qc[(qc["mode"] == "MS2") & (qc["calibration_source"] == "direct_ms1_ge2_anchors")]
    val_sample = pd.concat([
        direct_m2[direct_m2["drift_state"] == "undrifted_0ppm"].head(6),
        direct_m2[direct_m2["drift_state"] == "drifted_18_20ppm"].head(6),
    ])
    print("\nValidating empirical cross-file shift vs direct IUPAC anchors on 12 MS2 files...", flush=True)
    for _, r in val_sample.iterrows():
        ref = fisher_ref if r["container"] == "Fisher" else (axygen_ref if r["container"] == "Axygen" else blank_ref_full)
        n_in, emp_ppm, emp_mad = measure_empirical_shift(r["filepath"], ref, float(r["ms1_mz_low"]), float(r["ms1_mz_high"]))
        diff = emp_ppm - float(r["delta_ppm_file"]) if not np.isnan(emp_ppm) else np.nan
        val_rows.append({
            "filename": r["filename"], "container": r["container"], "nom_win": r["nom_win"],
            "direct_ppm": float(r["delta_ppm_file"]), "emp_n": n_in, "emp_ppm": emp_ppm,
            "emp_mad": emp_mad, "diff_ppm": round(diff, 4) if not np.isnan(diff) else np.nan,
        })
        print(f"  {r['container']:12s} {r['nom_win']:10s} direct={r['delta_ppm_file']:+6.2f} emp={emp_ppm:+6.2f} (n={n_in:2d}, MAD={emp_mad:.2f}) diff={diff:+.3f} ppm", flush=True)
    val_df = pd.DataFrame(val_rows)
    val_mae = float(np.mean(np.abs(val_df["diff_ppm"].dropna())))
    print(f"  Validation MAE vs direct IUPAC lock-mass: {val_mae:.3f} ppm (max={np.max(np.abs(val_df['diff_ppm'].dropna())):.3f} ppm)", flush=True)

    # 2. Measure ALL 81 non-direct (<2 clean IUPAC anchors) files directly from their own MS1 spectra!
    qc["emp_ref_n"] = np.nan
    qc["emp_ref_ppm"] = np.nan
    qc["emp_ref_mad_ppm"] = np.nan

    non_direct_idx = qc.index[qc["calibration_source"] != "direct_ms1_ge2_anchors"].tolist()
    print(f"\nMeasuring empirical cross-file shift for ALL {len(non_direct_idx)} non-direct (<2 IUPAC anchors) files...", flush=True)
    n_state_flipped = 0
    for k, idx in enumerate(non_direct_idx, 1):
        r = qc.loc[idx]
        ref = fisher_ref if r["container"] == "Fisher" else (axygen_ref if r["container"] == "Axygen" else blank_ref_full)
        n_in, emp_ppm, emp_mad = measure_empirical_shift(r["filepath"], ref, float(r["ms1_mz_low"]), float(r["ms1_mz_high"]))
        # If Blank-CheviD had few matches (e.g. high m/z empty blank window), retry with combined Fisher+Blank ref
        if n_in < 10 and r["container"] == "Blank-CheviD":
            n_in2, emp_ppm2, emp_mad2 = measure_empirical_shift(r["filepath"], fisher_ref, float(r["ms1_mz_low"]), float(r["ms1_mz_high"]))
            if n_in2 > n_in:
                n_in, emp_ppm, emp_mad = n_in2, emp_ppm2, emp_mad2

        qc.at[idx, "emp_ref_n"] = n_in
        qc.at[idx, "emp_ref_ppm"] = emp_ppm
        qc.at[idx, "emp_ref_mad_ppm"] = emp_mad

        old_delta = float(r["delta_ppm_file"])
        if n_in >= 8 and not np.isnan(emp_mad) and emp_mad <= 2.5:
            if abs(emp_ppm - old_delta) >= 5.0:
                n_state_flipped += 1
                print(
                    f"  ** STATE CORRECTION [{k:2d}/{len(non_direct_idx)}] {r['filename']}: "
                    f"old={old_delta:+6.2f} -> EMPIRICAL={emp_ppm:+6.3f} ppm (n={n_in}, MAD={emp_mad:.2f}) **",
                    flush=True
                )
            qc.at[idx, "delta_ppm_file"] = emp_ppm
            qc.at[idx, "calibration_source"] = "empirical_crossfile_calibrated_ref"
            qc.at[idx, "boundary_ambiguous"] = False
        elif n_in >= 3 and not np.isnan(emp_mad) and emp_mad <= 2.5:
            if abs(emp_ppm - old_delta) >= 5.0:
                n_state_flipped += 1
                print(
                    f"  ** STATE CORRECTION (n={n_in}) [{k:2d}/{len(non_direct_idx)}] {r['filename']}: "
                    f"old={old_delta:+6.2f} -> EMPIRICAL={emp_ppm:+6.3f} ppm (MAD={emp_mad:.2f}) **",
                    flush=True
                )
            qc.at[idx, "delta_ppm_file"] = emp_ppm
            qc.at[idx, "calibration_source"] = "empirical_crossfile_low_n_ref"
            qc.at[idx, "boundary_ambiguous"] = False

        if k % 20 == 0 or k == len(non_direct_idx):
            print(f"  [{k:2d}/{len(non_direct_idx)}] ({time.time()-t0:5.1f}s) {r['container']:12s} {r['nom_win']:11s} {r['rep_tag']:8s} -> n={n_in:2d}, emp={emp_ppm if not np.isnan(emp_ppm) else np.nan:+6.2f} ppm (MAD={emp_mad if not np.isnan(emp_mad) else np.nan:.2f})", flush=True)

    # Recompute drift_state
    qc["drift_state"] = np.where(
        qc["is_empty"], "empty",
        np.where(qc["delta_ppm_file"].abs() >= 8.0, "drifted_18_20ppm", "undrifted_0ppm")
    )

    # Re-evaluate MS2 transfer with updated delta_ppm_file
    m2_path = os.path.join(STEP1_DIR, "exploris_2026_lockmass_ms2_transfer.csv")
    m2_df = pd.read_csv(m2_path)
    shift_map = dict(zip(qc["filename"], qc["delta_ppm_file"]))
    state_map = dict(zip(qc["filename"], qc["drift_state"]))
    m2_df["delta_ppm_file"] = m2_df["filename"].map(shift_map)
    m2_df["drift_state"] = m2_df["filename"].map(state_map)
    corr_fmz = m2_df["frag_obs_mz"] / (1.0 + m2_df["delta_ppm_file"] * 1e-6)
    m2_df["frag_corr_err_ppm"] = np.round((corr_fmz - m2_df["frag_theo_mz"]) / m2_df["frag_theo_mz"] * 1e6, 4)
    m2_df.to_csv(m2_path, index=False)
    qc["ms2_corr_med_ppm"] = qc["filename"].map(m2_df.groupby("filename")["frag_corr_err_ppm"].median().round(4).to_dict())

    # Save updated QC tables
    qc.to_csv(QC_PATH, index=False)
    qc.to_csv(os.path.join(STEP1_DIR, "exploris_2026_lockmass_all168_qc.csv"), index=False)
    val_df.to_csv(os.path.join(STEP1_DIR, "exploris_2026_empirical_ref_validation.csv"), index=False)

    # Update step1_lockmass_summary.json
    sum_path = os.path.join(STEP1_DIR, "step1_lockmass_summary.json")
    with open(sum_path, "r") as f:
        summary = json.load(f)

    summary["by_drift_state"] = qc["drift_state"].value_counts().to_dict()
    summary["by_calibration_source"] = qc["calibration_source"].value_counts().to_dict()
    summary["n_boundary_ambiguous"] = int(qc["boundary_ambiguous"].sum())
    summary["boundary_ambiguous_files"] = qc[qc["boundary_ambiguous"]]["filename"].tolist()
    summary["empirical_ref_validation_mae_ppm"] = round(val_mae, 3)
    summary["n_state_corrections_by_empirical_ref"] = int(n_state_flipped)
    summary["r02_excl_summary"]["drift_states"] = qc[qc["is_r02_excl"]]["drift_state"].value_counts().to_dict()
    summary["hcd_method_lines_sample"] = hcd_lines[:15]

    with open(sum_path, "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== STEP 1B REFINEMENT COMPLETE ({time.time()-t0:.1f}s) ===", flush=True)
    print(f"State flips corrected by empirical cross-file ref: {n_state_flipped}")
    print(f"Remaining boundary_ambiguous: {int(qc['boundary_ambiguous'].sum())}")
    print("Calibration sources:", qc["calibration_source"].value_counts().to_dict())
    print("Drift states:", qc["drift_state"].value_counts().to_dict())
    print("R02-Excl drift states:", qc[qc["is_r02_excl"]]["drift_state"].value_counts().to_dict())
    if qc["boundary_ambiguous"].any():
        print(qc[qc["boundary_ambiguous"]][["creation_iso","filename","emp_ref_n","emp_ref_ppm","delta_ppm_file"]].to_string())


if __name__ == "__main__":
    main()
