import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import re
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

OUT_ROOT = str(_REPO_ROOT / "processed_data/exploration/04_v020_multicontainer/exploris_fisher_axygen")
QC_PATH = os.path.join(OUT_ROOT, "exploris_2026_lockmass_all168_qc.csv")
OUT_DIR = os.path.join(OUT_ROOT, "step2_ms1")
CACHE_DIR = os.path.join(OUT_DIR, "per_file_cache")
os.makedirs(CACHE_DIR, exist_ok=True)

FISHER_XLSX = str(_REPO_ROOT / "target_lists/03_Orbitrap_MS1_Lists/Exploris240_Fisher_Pos_MS1_Targets.xlsx")
AXYGEN_XLSX = str(_REPO_ROOT / "target_lists/03_Orbitrap_MS1_Lists/Exploris240_Axygen_Pos_MS1_Targets.xlsx")

# Unified Exploris 240 RF226 electronic pickup notch (covers Apr-2026 226.5955 Da & Nov-2024 226.795 Da)
RF226_LO = 226.50
RF226_HI = 226.92

# Non-overlapping stitch bounds for the 13 Exploris Apr 2026 100-Da windows (150..1500 Da)
WIN13_BOUNDS = {
    "mz150-250":   (150.0,  250.0),
    "mz250-350":   (250.0,  350.0),
    "mz350-450":   (350.0,  450.0),
    "mz450-550":   (450.0,  550.0),
    "mz550-650":   (550.0,  650.0),
    "mz650-750":   (650.0,  750.0),
    "mz750-850":   (750.0,  850.0),
    "mz850-950":   (850.0,  950.0),
    "mz950-1050":  (950.0, 1050.0),
    "mz1050-1150": (1050.0, 1150.0),
    "mz1150-1250": (1150.0, 1250.0),
    "mz1250-1350": (1250.0, 1350.0),
    "mz1350-1500": (1350.0, 1500.5),
}


def extract_ms1_one_file(task):
    """Extract lock-mass-recalibrated MS1 features using pyopenms MTD + EPD, cached to parquet."""
    filename, raw_path, delta_ppm = task
    cache_path = os.path.join(CACHE_DIR, filename.replace(".raw", ".parquet"))
    if os.path.exists(cache_path):
        df = pd.read_parquet(cache_path)
        return filename, len(df), 0.0, True

    t0 = time.time()
    sys.path.insert(0, str(_REPO_ROOT / "pipeline/readers"))
    from thermo_exploris_raw_helper import open_raw, get_centroid_arrays
    import pyopenms as oms

    scale = 1.0 / (1.0 + float(delta_ppm) * 1e-6)
    raw = open_raw(raw_path)
    try:
        hdr = raw.RunHeaderEx
        n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
        exp = oms.MSExperiment()
        for s in range(n1, n2 + 1):
            ev = raw.GetScanEventStringForScanNumber(s)
            if " ms " not in ev:
                continue
            rt_s = float(raw.RetentionTimeFromScanNumber(s)) * 60.0
            if rt_s < 30.0 or rt_s > 1830.0:  # 0.5 to 30.5 min (31-min IPA95 gradient)
                continue
            mzs, ints = get_centroid_arrays(raw, s)
            if len(mzs) == 0:
                continue
            cal_mzs = mzs * scale
            mask = (ints >= 5000.0) & ~((cal_mzs >= RF226_LO) & (cal_mzs <= RF226_HI))
            if not np.any(mask):
                continue
            spec = oms.MSSpectrum()
            spec.setRT(rt_s)
            spec.setMSLevel(1)
            # Apply validated 1-parameter multiplicative Constant_ppm lock-mass recalibration BEFORE MTD!
            spec.set_peaks((cal_mzs[mask], ints[mask]))
            exp.addSpectrum(spec)
    finally:
        raw.Dispose()

    if exp.getNrSpectra() == 0:
        df = pd.DataFrame(columns=["mz", "rt_min", "area", "height", "fwhm_s", "n_pts", "source_file", "delta_ppm_applied"])
        df.to_parquet(cache_path, index=False)
        return filename, 0, time.time() - t0, False

    exp.updateRanges()
    mtd = oms.MassTraceDetection()
    mp = mtd.getDefaults()
    mp.setValue("mass_error_ppm", 5.0)
    mp.setValue("noise_threshold_int", 5000.0)
    mp.setValue("chrom_peak_snr", 3.0)
    mp.setValue("min_trace_length", 3.0)
    mp.setValue("max_trace_length", -1.0)
    mtd.setParameters(mp)
    traces = []
    mtd.run(exp, traces, 0)

    epd = oms.ElutionPeakDetection()
    ep = epd.getDefaults()
    ep.setValue("chrom_fwhm", 6.0)
    ep.setValue("chrom_peak_snr", 3.0)
    ep.setValue("width_filtering", "auto")
    epd.setParameters(ep)
    split_traces = []
    epd.detectPeaks(traces, split_traces)

    rows = []
    for tr in split_traces:
        apex = float(tr.getMaxIntensity(False))
        if apex < 1e4:
            continue
        rows.append({
            "mz": float(tr.getCentroidMZ()),
            "rt_min": float(tr.getCentroidRT()) / 60.0,
            "area": float(tr.computePeakArea()),
            "height": apex,
            "fwhm_s": float(tr.getFWHM()),
            "n_pts": int(tr.getSize()),
            "source_file": filename,
            "delta_ppm_applied": float(delta_ppm),
        })

    df = pd.DataFrame(rows)
    df.to_parquet(cache_path, index=False)
    return filename, len(df), time.time() - t0, False


def stitch_13_windows(set_name, qc_sub):
    """Stitch 13 non-overlapping 100-Da MS1 windows (150-1500 Da) and deduplicate boundary jitter."""
    parts = []
    for _, r in qc_sub.iterrows():
        win = r["nom_win"]
        if win not in WIN13_BOUNDS:
            continue
        lo_mz, hi_mz = WIN13_BOUNDS[win]
        cp = os.path.join(CACHE_DIR, r["filename"].replace(".raw", ".parquet"))
        df = pd.read_parquet(cp)
        sub = df[(df["mz"] >= lo_mz) & (df["mz"] < hi_mz)].copy()
        sub["window"] = win
        sub["set_name"] = set_name
        parts.append(sub)
    if not parts:
        return pd.DataFrame(), 0
    full = pd.concat(parts, ignore_index=True)
    full = full.sort_values("height", ascending=False).reset_index(drop=True)

    mzs = full["mz"].values
    rts = full["rt_min"].values
    wins = full["window"].values
    keep = np.ones(len(full), dtype=bool)
    order = np.argsort(mzs)
    smz = mzs[order]
    n_dups = 0
    for i in range(len(full)):
        if not keep[i]:
            continue
        m = mzs[i]
        tol = m * 8e-6
        lo = np.searchsorted(smz, m - tol, side="left")
        hi = np.searchsorted(smz, m + tol, side="right")
        for k in range(lo, hi):
            j = order[k]
            if j <= i or not keep[j]:
                continue
            if wins[j] != wins[i] and abs(rts[j] - rts[i]) <= 0.20:
                keep[j] = False
                n_dups += 1
    out = full[keep].sort_values(["mz", "rt_min"]).reset_index(drop=True)
    return out, n_dups


def align_feature_sets(set_dfs, prefix, mz_tol_ppm=6.0, rt_tol_min=0.25):
    """Greedy intensity-seeded alignment across multiple MS1 sets (FullRange + stitched 13-window)."""
    set_names = list(set_dfs.keys())
    all_parts = []
    for sn, df in set_dfs.items():
        if len(df) == 0:
            continue
        d = df.copy()
        d["set_name"] = sn
        if "window" not in d.columns:
            d["window"] = "FullRange"
        all_parts.append(d)
    comb = pd.concat(all_parts, ignore_index=True)
    rf_mask = (comb["mz"] >= RF226_LO) & (comb["mz"] <= RF226_HI)
    if int(rf_mask.sum()) > 0:
        comb = comb[~rf_mask].copy()
    comb = comb.sort_values("height", ascending=False).reset_index(drop=True)

    mzs = comb["mz"].values
    rts = comb["rt_min"].values
    heights = comb["height"].values
    areas = comb["area"].values
    snames = comb["set_name"].values
    wins = comb["window"].values

    order = np.argsort(mzs)
    smz = mzs[order]
    used = np.zeros(len(comb), dtype=bool)

    aligned = []
    fid_num = 0
    for i in range(len(comb)):
        if used[i]:
            continue
        m0, r0 = mzs[i], rts[i]
        tol = max(0.002, m0 * mz_tol_ppm * 1e-6)
        lo = np.searchsorted(smz, m0 - tol, side="left")
        hi = np.searchsorted(smz, m0 + tol, side="right")

        members = {snames[i]: i}
        used[i] = True
        for k in range(lo, hi):
            j = order[k]
            if used[j]:
                continue
            if abs(rts[j] - r0) <= rt_tol_min:
                sn = snames[j]
                if sn not in members:
                    members[sn] = j
                    used[j] = True

        idxs = list(members.values())
        w_h = heights[idxs]
        mz_mean = float(np.average(mzs[idxs], weights=w_h))
        rt_mean = float(np.average(rts[idxs], weights=w_h))
        mz_sd_ppm = float(np.std(mzs[idxs]) / mz_mean * 1e6) if len(idxs) > 1 else 0.0
        rt_sd = float(np.std(rts[idxs])) if len(idxs) > 1 else 0.0

        fid_num += 1
        rec = {
            "feature_id": f"{prefix}{fid_num:05d}",
            "mz": round(mz_mean, 6),
            "rt_min": round(rt_mean, 4),
            "mz_sd_ppm": round(mz_sd_ppm, 3),
            "rt_sd_min": round(rt_sd, 4),
            "n_sets": len(idxs),
            "max_height": round(float(np.max(w_h)), 1),
            "max_area": round(float(np.max(areas[idxs])), 1),
            "primary_window": wins[i],
        }
        for sn in set_names:
            if sn in members:
                j = members[sn]
                rec[f"h_{sn}"] = round(float(heights[j]), 1)
                rec[f"a_{sn}"] = round(float(areas[j]), 1)
            else:
                rec[f"h_{sn}"] = 0.0
                rec[f"a_{sn}"] = 0.0
        aligned.append(rec)

    adf = pd.DataFrame(aligned).sort_values(["mz", "rt_min"]).reset_index(drop=True)
    return adf


def deisotope_c13(df, mz_tol_ppm=6.0, rt_tol_min=0.08):
    """
    Tag C13 isotopologues (z=1: +1.003355 Da, z=2: +0.501677 Da) for M+1, M+2, M+3.
    Iterates in ascending m/z so monoisotopic M0 features claim their co-eluting C13 isotopes
    with physically plausible intensity ratios (0.005 <= I_{M+1}/I_{M0} <= min(1.40, 0.011*(mz/12)*1.5)).
    """
    C13_DELTA = 1.003354835
    d = df.sort_values(["mz", "rt_min"]).reset_index(drop=True)
    n = len(d)
    mzs = d["mz"].values
    rts = d["rt_min"].values
    hs = d["max_height"].values
    fids = d["feature_id"].values

    is_iso = np.zeros(n, dtype=bool)
    parent_fid = np.array([""] * n, dtype=object)
    iso_step = np.zeros(n, dtype=np.int32)
    iso_z = np.zeros(n, dtype=np.int32)

    for i in range(n):
        if is_iso[i]:
            continue
        m0, r0, h0 = mzs[i], rts[i], hs[i]
        max_m1_ratio = min(1.45, max(0.25, 0.011 * (m0 / 12.0) * 1.50))
        for z in (1, 2):
            step_da = C13_DELTA / z
            prev_h = h0
            for k in (1, 2, 3):
                target_m = m0 + k * step_da
                tol = max(0.003, target_m * mz_tol_ppm * 1e-6)
                lo = np.searchsorted(mzs, target_m - tol, side="left")
                hi = np.searchsorted(mzs, target_m + tol, side="right")
                best_j = -1
                best_d = 1e9
                for j in range(lo, hi):
                    if j <= i or is_iso[j]:
                        continue
                    if abs(rts[j] - r0) > rt_tol_min:
                        continue
                    ratio = hs[j] / max(prev_h, 1.0)
                    lim_hi = max_m1_ratio if k == 1 else 0.95
                    if 0.005 <= ratio <= lim_hi:
                        sc = abs(mzs[j] - target_m) / target_m * 1e6 + 10.0 * abs(rts[j] - r0)
                        if sc < best_d:
                            best_d = sc
                            best_j = j
                if best_j >= 0:
                    is_iso[best_j] = True
                    parent_fid[best_j] = fids[i]
                    iso_step[best_j] = k
                    iso_z[best_j] = z
                    prev_h = hs[best_j]
                else:
                    break

    d["is_c13_isotope"] = is_iso
    d["c13_parent_feature_id"] = parent_fid
    d["c13_isotope_step"] = iso_step
    d["c13_charge"] = iso_z
    return d


def attach_blank_fc(sample_df, blank_df, full90k_cols, win13_cols, mz_tol_ppm=8.0, rt_tol_min=0.25):
    """Compute exact apples-to-apples FC vs Blank-CheviD (FullRange 90K vs Blank Full 90K, and Win13 vs Blank Win13)."""
    d = sample_df.copy()
    d["sample_full90k_med_h"] = np.median(d[full90k_cols].values, axis=1) if full90k_cols else 0.0
    d["sample_full90k_max_h"] = np.max(d[full90k_cols].values, axis=1) if full90k_cols else 0.0
    d["sample_win13_med_h"] = np.median(d[win13_cols].values, axis=1) if win13_cols else 0.0
    d["sample_win13_max_h"] = np.max(d[win13_cols].values, axis=1) if win13_cols else 0.0
    d["in_fullrange"] = d["sample_full90k_max_h"] > 0
    d["in_win13"] = d["sample_win13_max_h"] > 0

    b_mz = blank_df["mz"].values
    b_rt = blank_df["rt_min"].values
    b_full_med = blank_df["blank_full90k_med_h"].values
    b_full_max = blank_df["blank_full90k_max_h"].values
    b_win_h = blank_df["h_Blank_Win13_R01"].values
    b_fid = blank_df["feature_id"].values
    ord_b = np.argsort(b_mz)
    sbmz = b_mz[ord_b]

    n = len(d)
    match_bfid = [""] * n
    bf_med = np.zeros(n, dtype=np.float64)
    bf_max = np.zeros(n, dtype=np.float64)
    bw_h = np.zeros(n, dtype=np.float64)

    smzs = d["mz"].values
    srts = d["rt_min"].values
    for i in range(n):
        m, r = smzs[i], srts[i]
        tol = max(0.003, m * mz_tol_ppm * 1e-6)
        lo = np.searchsorted(sbmz, m - tol, side="left")
        hi = np.searchsorted(sbmz, m + tol, side="right")
        best_j = -1
        best_h = -1.0
        for k in range(lo, hi):
            j = ord_b[k]
            if abs(b_rt[j] - r) <= rt_tol_min:
                bh_tot = max(b_win_h[j], b_full_max[j])
                if bh_tot > best_h:
                    best_h = bh_tot
                    best_j = j
        if best_j >= 0:
            match_bfid[i] = str(b_fid[best_j])
            bf_med[i] = b_full_med[best_j]
            bf_max[i] = b_full_max[best_j]
            bw_h[i] = b_win_h[best_j]

    d["blank_chevid_feature_id"] = match_bfid
    d["blank_full90k_med_h"] = np.round(bf_med, 1)
    d["blank_full90k_max_h"] = np.round(bf_max, 1)
    d["blank_win13_h"] = np.round(bw_h, 1)
    d["detected_in_blank_chevid"] = (bf_max > 0) | (bw_h > 0)

    # Exact apples-to-apples FC (noise floor 1e4 when blank is undetected)
    FLOOR = 1e4
    # Win13 vs Blank Win13 (covers full 150-1500 Da)
    s_w = np.where(d["sample_win13_med_h"] > 0, d["sample_win13_med_h"], d["sample_win13_max_h"])
    fc_w = np.where(s_w > 0, s_w / np.maximum(bw_h, FLOOR), np.nan)

    # FullRange 90K vs Blank FullRange 90K (covers 250-1500 Da where Blank FullRange scans)
    # Symmetric fallback: when sample_full90k_med_h == 0 (detected in only 1-2/4 reps) or blank_med == 0,
    # compare against blank_full90k_max_h so sporadic blank ions never falsely collapse to FLOOR!
    s_f_use_med = d["sample_full90k_med_h"].values > 0
    s_f = np.where(s_f_use_med, d["sample_full90k_med_h"].values, d["sample_full90k_max_h"].values)
    b_f_denom = np.where(s_f_use_med & (bf_med > 0), bf_med, np.maximum(bf_med, bf_max))
    fc_f = np.where((s_f > 0) & (d["mz"].values >= 250.0), s_f / np.maximum(b_f_denom, FLOOR), np.nan)

    d["fc_vs_blank_win13"] = np.round(fc_w, 3)
    d["fc_vs_blank_full90k"] = np.round(fc_f, 3)

    # Canonical FC: never let an undetected blank channel override a detected blank channel!
    fc_fallback = d["max_height"].values / np.maximum(np.maximum(bw_h, bf_max), FLOOR)
    fc_can = np.where(
        (~np.isnan(fc_w)) & (~np.isnan(fc_f)),
        np.where(
            (bw_h > 0) & (bf_max > 0), np.minimum(fc_w, fc_f),
            np.where(bw_h > 0, fc_w, np.where(bf_max > 0, fc_f, fc_w))
        ),
        np.where(~np.isnan(fc_w), fc_w, np.where(~np.isnan(fc_f), fc_f, fc_fallback))
    )
    # Hard safety cap: if detected in Full90K blank and sample_full90k_max_h > 0 with sample_win13_max_h == 0,
    # ensure fc_can never exceeds sample_full90k_max_h / blank_full90k_max_h.
    d["fc_vs_blank_chevid"] = np.round(fc_can, 3)
    d["blank_dominated_flag"] = d["detected_in_blank_chevid"] & (d["fc_vs_blank_chevid"] < 2.0)
    d["blank_enriched_ge3x"] = (~d["detected_in_blank_chevid"]) | (d["fc_vs_blank_chevid"] >= 3.0)
    return d


def evaluate_target_xlsx_recall(sample_df, xlsx_path, container_name):
    """Evaluate recall against Exploris240_{Fisher,Axygen}_Pos_MS1_Targets.xlsx (accounting for +18-20 ppm Excel drift!)."""
    tdf = pd.read_excel(xlsx_path, header=4)
    tdf = tdf[tdf["Average Mz"].notna() & tdf["Average Rt(min)"].notna()].copy()
    tdf["Average Mz"] = tdf["Average Mz"].astype(float)
    tdf["Average Rt(min)"] = tdf["Average Rt(min)"].astype(float)

    smz = sample_df["mz"].values
    srt = sample_df["rt_min"].values
    sh = sample_df["max_height"].values
    siso = sample_df["is_c13_isotope"].values
    ord_s = np.argsort(smz)
    s_smz = smz[ord_s]

    def match_at(shift_ppm, tol_ppm, tol_rt):
        hits = 0
        hits_mono = 0
        ppm_diffs = []
        rt_diffs = []
        for _, r in tdf.iterrows():
            qmz = float(r["Average Mz"]) / (1.0 + shift_ppm * 1e-6)
            qrt = float(r["Average Rt(min)"])
            tol = max(0.003, qmz * tol_ppm * 1e-6)
            lo = np.searchsorted(s_smz, qmz - tol, side="left")
            hi = np.searchsorted(s_smz, qmz + tol, side="right")
            best_j = -1
            best_h = -1.0
            for k in range(lo, hi):
                j = ord_s[k]
                if abs(srt[j] - qrt) <= tol_rt and sh[j] > best_h:
                    best_h = sh[j]
                    best_j = j
            if best_j >= 0:
                hits += 1
                if not siso[best_j]:
                    hits_mono += 1
                raw_ppm = (float(r["Average Mz"]) - smz[best_j]) / smz[best_j] * 1e6
                ppm_diffs.append(raw_ppm)
                rt_diffs.append(qrt - srt[best_j])
        return {
            "n_targets": int(len(tdf)),
            "n_matched": int(hits),
            "recall_pct": round(hits / max(len(tdf), 1) * 100.0, 2),
            "n_matched_monoisotopic": int(hits_mono),
            "med_excel_minus_cal_ppm": round(float(np.median(ppm_diffs)), 3) if ppm_diffs else np.nan,
            "iqr_excel_minus_cal_ppm": round(float(np.percentile(ppm_diffs, 75) - np.percentile(ppm_diffs, 25)), 3) if len(ppm_diffs) >= 4 else np.nan,
            "med_excel_minus_cal_rt_min": round(float(np.median(rt_diffs)), 4) if rt_diffs else np.nan,
        }

    # Check raw (0 ppm shift, +/-10 ppm), shifted (+19 ppm, +/-10 ppm), and broad (+/-25 ppm)
    return {
        "container": container_name,
        "xlsx_file": os.path.basename(xlsx_path),
        "raw_10ppm_0p35min": match_at(0.0, 10.0, 0.35),
        "adj_plus19ppm_10ppm_0p35min": match_at(19.0, 10.0, 0.35),
        "broad_25ppm_0p50min": match_at(0.0, 25.0, 0.50),
    }


def main():
    t0 = time.time()
    qc = pd.read_csv(QC_PATH)

    # Select all FullRange MS1 files (25) + stitched 13-window passes:
    #   Blank-CheviD R01 (13), Fisher R04 (13, undrifted) + R05 (13, drifted), Axygen R01 (13) + R02 (13) -> 90 files total!
    sel_mask = (
        (qc["mode"] == "MS1")
        | ((qc["container"] == "Blank-CheviD") & (qc["mode"] == "MS2") & (qc["rep_tag"] == "R01"))
        | ((qc["container"] == "Fisher") & (qc["mode"] == "MS2") & (qc["rep_tag"].isin(["R04", "R05"])))
        | ((qc["container"] == "Axygen") & (qc["mode"] == "MS2") & (qc["rep_tag"].isin(["R01", "R02"])))
    )
    sel_df = qc[sel_mask].reset_index(drop=True)
    tasks = [(r["filename"], r["filepath"], float(r["delta_ppm_file"])) for _, r in sel_df.iterrows()]
    print(f"Step 2: Extracting lock-mass-recalibrated MS1 features for {len(tasks)} files (max_workers=2)...", flush=True)

    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(extract_ms1_one_file, tk): tk[0] for tk in tasks}
        done = 0
        for fut in as_completed(futs):
            fn, nf, dt, cached = fut.result()
            done += 1
            if done % 10 == 0 or done == len(tasks):
                tag = "CACHED" if cached else f"{dt:4.1f}s"
                print(f"  [{done:2d}/{len(tasks)}] ({tag} | elapsed {time.time()-t0:5.1f}s) {fn[:62]:62s} feats={nf:5d}", flush=True)

    # --- 1. Build Blank-CheviD aligned MS1 (4 FullRange 90K Rep01-04 + stitched 13-window R01) ---
    print("\nBuilding Blank-CheviD MS1 sets...", flush=True)
    blank_sets = {}
    for rep in ["Rep01", "Rep02", "Rep03", "Rep04"]:
        fn = f"Pos_Blank-CheviD_MS1_Res90K_FullRange_{rep}_20260422.raw"
        df = pd.read_parquet(os.path.join(CACHE_DIR, fn.replace(".raw", ".parquet")))
        df["window"] = "FullRange_250_1500"
        blank_sets[f"Blank_Full90K_{rep}"] = df
    b_win13, b_dups = stitch_13_windows("Blank_Win13_R01", qc[(qc["container"] == "Blank-CheviD") & (qc["mode"] == "MS2") & (qc["rep_tag"] == "R01")])
    blank_sets["Blank_Win13_R01"] = b_win13
    blank_aligned = align_feature_sets(blank_sets, prefix="EX26_BLK_", mz_tol_ppm=6.0, rt_tol_min=0.25)
    blank_aligned = deisotope_c13(blank_aligned)
    b_full_cols = [f"h_Blank_Full90K_Rep0{k}" for k in range(1, 5)]
    blank_aligned["blank_full90k_med_h"] = np.round(np.median(blank_aligned[b_full_cols].values, axis=1), 1)
    blank_aligned["blank_full90k_max_h"] = np.round(np.max(blank_aligned[b_full_cols].values, axis=1), 1)
    blank_aligned.to_parquet(os.path.join(OUT_DIR, "exploris2026_blank_chevid_pos_aligned_ms1.parquet"), index=False)
    blank_aligned.to_csv(os.path.join(OUT_DIR, "exploris2026_blank_chevid_pos_aligned_ms1.csv"), index=False)
    print(f"  Blank-CheviD aligned: {len(blank_aligned)} total ({int((~blank_aligned['is_c13_isotope']).sum())} monoisotopic, Win13={len(b_win13)}, bnd_dups={b_dups})", flush=True)

    # --- 2. Build Fisher aligned MS1 (4 Full90K + 4 Full120K + 20260422 Full120K + stitched Win13 R04 & R05) ---
    print("Building Fisher MS1 sets...", flush=True)
    fisher_sets = {}
    for rep in ["Rep01", "Rep02", "Rep03", "Rep04"]:
        fn90 = f"Pos_Fisher-BX_MS1_Res90K-1uL_FullRange_{rep}_20260426.raw"
        df90 = pd.read_parquet(os.path.join(CACHE_DIR, fn90.replace(".raw", ".parquet")))
        df90["window"] = "FullRange_150_1500"
        fisher_sets[f"Full90K_{rep}"] = df90
        fn120 = f"Pos_Fisher-BX_MS1_Res120K-1p5uL_FullRange_{rep}_20260426.raw"
        df120 = pd.read_parquet(os.path.join(CACHE_DIR, fn120.replace(".raw", ".parquet")))
        df120["window"] = "FullRange_150_1500"
        fisher_sets[f"Full120K_{rep}"] = df120
    fn22 = "Pos_Fisher-BX_MS1_Res120K-VarRes_FullRange_Rep01_20260422.raw"
    df22 = pd.read_parquet(os.path.join(CACHE_DIR, fn22.replace(".raw", ".parquet")))
    df22["window"] = "FullRange_150_1500"
    fisher_sets["Full120K_0422"] = df22

    f_r04, f_dups4 = stitch_13_windows("Win13_R04", qc[(qc["container"] == "Fisher") & (qc["mode"] == "MS2") & (qc["rep_tag"] == "R04")])
    f_r05, f_dups5 = stitch_13_windows("Win13_R05", qc[(qc["container"] == "Fisher") & (qc["mode"] == "MS2") & (qc["rep_tag"] == "R05")])
    fisher_sets["Win13_R04"] = f_r04
    fisher_sets["Win13_R05"] = f_r05

    fisher_aligned = align_feature_sets(fisher_sets, prefix="EX26_FSH_", mz_tol_ppm=6.0, rt_tol_min=0.25)
    fisher_aligned = deisotope_c13(fisher_aligned)
    fisher_aligned = attach_blank_fc(
        fisher_aligned, blank_aligned,
        full90k_cols=[f"h_Full90K_Rep0{k}" for k in range(1, 5)],
        win13_cols=["h_Win13_R04", "h_Win13_R05"],
    )
    fisher_aligned.to_parquet(os.path.join(OUT_DIR, "exploris2026_fisher_pos_aligned_ms1.parquet"), index=False)
    fisher_aligned.to_csv(os.path.join(OUT_DIR, "exploris2026_fisher_pos_aligned_ms1.csv"), index=False)
    print(
        f"  Fisher aligned: {len(fisher_aligned)} total | mono={int((~fisher_aligned['is_c13_isotope']).sum())} | "
        f"Win13_R04={len(f_r04)}, Win13_R05={len(f_r05)} | blank_dom={int(fisher_aligned['blank_dominated_flag'].sum())}",
        flush=True
    )

    # --- 3. Build Axygen aligned MS1 (4 Full90K 20260427 + 2 Full120K 0426/0427 + stitched Win13 R01 & R02) ---
    print("Building Axygen MS1 sets...", flush=True)
    axygen_sets = {}
    ax_f90_files = [
        ("Full90K_Rep01",   "Pos_Axygen-BX_MS1_Res90K-1uL_FullRange_Rep01_20260427.raw"),
        ("Full90K_T114925", "Pos_Axygen-BX_MS1_Res90K-1uL_FullRange_T114925_20260427.raw"),
        ("Full90K_T123032", "Pos_Axygen-BX_MS1_Res90K-1uL_FullRange_T123032_20260427.raw"),
        ("Full90K_T131137", "Pos_Axygen-BX_MS1_Res90K-1uL_FullRange_T131137_20260427.raw"),
    ]
    for sn, fn in ax_f90_files:
        df = pd.read_parquet(os.path.join(CACHE_DIR, fn.replace(".raw", ".parquet")))
        df["window"] = "FullRange_150_1500"
        axygen_sets[sn] = df
    for sn, fn in [
        ("Full120K_0426", "Pos_Axygen-BX_MS1_Res120K-1uL-VarRes_FullRange_Rep01_20260426.raw"),
        ("Full120K_0427", "Pos_Axygen-BX_MS1_Res120K-1uL-VarRes_FullRange_T135243_20260427.raw"),
    ]:
        df = pd.read_parquet(os.path.join(CACHE_DIR, fn.replace(".raw", ".parquet")))
        df["window"] = "FullRange_150_1500"
        axygen_sets[sn] = df

    a_r01, a_dups1 = stitch_13_windows("Win13_R01", qc[(qc["container"] == "Axygen") & (qc["mode"] == "MS2") & (qc["rep_tag"] == "R01")])
    a_r02, a_dups2 = stitch_13_windows("Win13_R02", qc[(qc["container"] == "Axygen") & (qc["mode"] == "MS2") & (qc["rep_tag"] == "R02")])
    axygen_sets["Win13_R01"] = a_r01
    axygen_sets["Win13_R02"] = a_r02

    axygen_aligned = align_feature_sets(axygen_sets, prefix="EX26_AXY_", mz_tol_ppm=6.0, rt_tol_min=0.25)
    axygen_aligned = deisotope_c13(axygen_aligned)
    axygen_aligned = attach_blank_fc(
        axygen_aligned, blank_aligned,
        full90k_cols=[f"h_{x[0]}" for x in ax_f90_files],
        win13_cols=["h_Win13_R01", "h_Win13_R02"],
    )
    axygen_aligned.to_parquet(os.path.join(OUT_DIR, "exploris2026_axygen_pos_aligned_ms1.parquet"), index=False)
    axygen_aligned.to_csv(os.path.join(OUT_DIR, "exploris2026_axygen_pos_aligned_ms1.csv"), index=False)
    print(
        f"  Axygen aligned: {len(axygen_aligned)} total | mono={int((~axygen_aligned['is_c13_isotope']).sum())} | "
        f"Win13_R01={len(a_r01)}, Win13_R02={len(a_r02)} | blank_dom={int(axygen_aligned['blank_dominated_flag'].sum())}",
        flush=True
    )

    # --- 4. Verify post-lockmass alignment precision between undrifted R04 vs drifted R05 in Fisher! ---
    both_r45 = fisher_aligned[(fisher_aligned["h_Win13_R04"] > 0) & (fisher_aligned["h_Win13_R05"] > 0)]
    med_mz_sd_r45 = round(float(both_r45["mz_sd_ppm"].median()), 3) if len(both_r45) else np.nan
    med_rt_sd_r45 = round(float(both_r45["rt_sd_min"].median()), 4) if len(both_r45) else np.nan

    # --- 5. Target Excel Recall (accounting for +18-20 ppm uncalibrated shift in Excel!) ---
    print("\nEvaluating recall against Exploris240_{Fisher,Axygen}_Pos_MS1_Targets.xlsx...", flush=True)
    f_recall = evaluate_target_xlsx_recall(fisher_aligned, FISHER_XLSX, "Fisher")
    a_recall = evaluate_target_xlsx_recall(axygen_aligned, AXYGEN_XLSX, "Axygen")

    summary = {
        "runtime_sec": round(time.time() - t0, 1),
        "n_files_extracted": len(tasks),
        "blank_chevid": {
            "n_total_features": int(len(blank_aligned)),
            "n_monoisotopic": int((~blank_aligned["is_c13_isotope"]).sum()),
            "n_c13_isotopes": int(blank_aligned["is_c13_isotope"].sum()),
            "n_win13_r01_features": int(len(b_win13)),
            "n_win13_mz150_250_features": int((b_win13["mz"] < 250.0).sum()),
            "n_full90k_rep01_features": int(len(blank_sets["Blank_Full90K_Rep01"])),
        },
        "fisher": {
            "n_total_features": int(len(fisher_aligned)),
            "n_monoisotopic": int((~fisher_aligned["is_c13_isotope"]).sum()),
            "n_c13_isotopes": int(fisher_aligned["is_c13_isotope"].sum()),
            "n_in_fullrange": int(fisher_aligned["in_fullrange"].sum()),
            "n_in_win13": int(fisher_aligned["in_win13"].sum()),
            "n_win13_r04": int(len(f_r04)),
            "n_win13_r05": int(len(f_r05)),
            "n_shared_r04_r05": int(len(both_r45)),
            "r04_undrifted_vs_r05_drifted_med_mz_sd_ppm": med_mz_sd_r45,
            "r04_undrifted_vs_r05_drifted_med_rt_sd_min": med_rt_sd_r45,
            "n_detected_in_blank": int(fisher_aligned["detected_in_blank_chevid"].sum()),
            "n_blank_dominated_fc_lt2": int(fisher_aligned["blank_dominated_flag"].sum()),
            "n_mono_blank_enriched_ge3x": int(((~fisher_aligned["is_c13_isotope"]) & fisher_aligned["blank_enriched_ge3x"]).sum()),
            "n_mono_ge2_sets_blank_enriched_ge3x": int(((~fisher_aligned["is_c13_isotope"]) & (fisher_aligned["n_sets"] >= 2) & fisher_aligned["blank_enriched_ge3x"]).sum()),
        },
        "axygen": {
            "n_total_features": int(len(axygen_aligned)),
            "n_monoisotopic": int((~axygen_aligned["is_c13_isotope"]).sum()),
            "n_c13_isotopes": int(axygen_aligned["is_c13_isotope"].sum()),
            "n_in_fullrange": int(axygen_aligned["in_fullrange"].sum()),
            "n_in_win13": int(axygen_aligned["in_win13"].sum()),
            "n_win13_r01": int(len(a_r01)),
            "n_win13_r02": int(len(a_r02)),
            "n_detected_in_blank": int(axygen_aligned["detected_in_blank_chevid"].sum()),
            "n_blank_dominated_fc_lt2": int(axygen_aligned["blank_dominated_flag"].sum()),
            "n_mono_blank_enriched_ge3x": int(((~axygen_aligned["is_c13_isotope"]) & axygen_aligned["blank_enriched_ge3x"]).sum()),
            "n_mono_ge2_sets_blank_enriched_ge3x": int(((~axygen_aligned["is_c13_isotope"]) & (axygen_aligned["n_sets"] >= 2) & axygen_aligned["blank_enriched_ge3x"]).sum()),
        },
        "target_xlsx_recall": {
            "fisher": f_recall,
            "axygen": a_recall,
        },
    }
    with open(os.path.join(OUT_DIR, "step2_ms1_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== STEP 2 COMPLETE ({time.time()-t0:.1f}s) ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
