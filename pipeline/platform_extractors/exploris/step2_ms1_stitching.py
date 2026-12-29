import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import re
import time
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

RAW_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Thermo_Exploris240")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris/step2_ms1")
CACHE_DIR = os.path.join(OUT_DIR, "per_file_cache")
os.makedirs(CACHE_DIR, exist_ok=True)

# 36 core MS1 files to process (excluding empty file & 21.6-min Oct 30 pilot gradient)
MS1_SETS = {
    "Pos_E27_Win_120K_1115": [
        ("160-212",   160.0,  212.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz160-212_Rep01_20241115.raw"),
        ("219-510",   219.0,  505.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz219-510_Rep01_20241115.raw"),
        ("500-760",   505.0,  755.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241115.raw"),
        ("750-1010",  755.0, 1005.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz750-1010_Rep01_20241115.raw"),
        ("1000-1260",1005.0, 1255.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz1000-1260_Rep01_20241115.raw"),
        ("1025-1440",1255.0, 1440.5, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz1025-1440_Rep01_20241115.raw"),
    ],
    "Pos_E27_Win_120K_1112": [
        ("160-212",   160.0,  212.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz160-212_Rep01_20241112.raw"),
        ("219-510",   219.0,  505.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz219-510_Rep01_20241112.raw"),
        ("500-760",   505.0,  755.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241112.raw"),
        ("750-1010",  755.0, 1005.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz750-1010_Rep01_20241112.raw"),
        ("1000-1260",1005.0, 1255.0, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz1000-1260_Rep01_20241112.raw"),
        ("1025-1440",1255.0, 1440.5, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz1025-1440_Rep01_20241112.raw"),
    ],
    "Pos_E30_Win_120K_1112": [
        ("160-212",   160.0,  212.0, "Pos_Eppendorf-E30-BX_MS1_Res120K_mz160-212_Rep01_20241112.raw"),
        ("219-510",   219.0,  505.0, "Pos_Eppendorf-E30-BX_MS1_Res120K_mz219-510_Rep01_20241112.raw"),
        ("500-760",   505.0,  755.0, "Pos_Eppendorf-E30-BX_MS1_Res120K_mz500-760_Rep01_20241112.raw"),
        ("750-1010",  755.0, 1005.0, "Pos_Eppendorf-E30-BX_MS1_Res120K_mz750-1010_Rep01_20241112.raw"),
        ("1000-1260",1005.0, 1255.0, "Pos_Eppendorf-E30-BX_MS1_Res120K_mz1000-1260_Rep01_20241112.raw"),
        ("1025-1440",1255.0, 1440.5, "Pos_Eppendorf-E30-BX_MS1_Res120K_mz1025-1440_Rep01_20241112.raw"),
    ],
    "Pos_E27_Win_45K_1115": [
        ("160-212",   160.0,  212.0, "Pos_Eppendorf-E27-BX_MS1_Res45K_mz160-212_Rep01_20241115.raw"),
        ("219-510",   219.0,  505.0, "Pos_Eppendorf-E27-BX_MS1_Res45K_mz219-510_Rep01_20241115.raw"),
        ("500-760",   505.0,  755.0, "Pos_Eppendorf-E27-BX_MS1_Res45K_mz500-760_Rep01_20241115.raw"),
        ("750-1010",  755.0, 1005.0, "Pos_Eppendorf-E27-BX_MS1_Res45K_mz750-1010_Rep01_20241115.raw"),
        ("1000-1260",1005.0, 1255.0, "Pos_Eppendorf-E27-BX_MS1_Res45K_mz1000-1260_Rep01_20241115.raw"),
        ("1025-1440",1255.0, 1440.5, "Pos_Eppendorf-E27-BX_MS1_Res45K_mz1025-1440_Rep01_20241115.raw"),
    ],
    "Pos_E27_Full150_120K_1115": [
        ("150-1500",  150.0, 1500.5, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz150-1500_Rep01_20241115.raw"),
    ],
    "Pos_E27_Full250_120K_1115": [
        ("250-1500",  250.0, 1500.5, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz250-1500_Rep01_20241115.raw"),
    ],
    "Pos_E27_Full150_45K_1115": [
        ("150-1500",  150.0, 1500.5, "Pos_Eppendorf-E27-BX_MS1_Res45K_mz150-1500_Rep01_20241115.raw"),
    ],
    "Pos_E27_Full250_45K_1115": [
        ("250-1500",  250.0, 1500.5, "Pos_Eppendorf-E27-BX_MS1_Res45K_mz250-1500_Rep01_20241115.raw"),
    ],
    "Neg_E27_Win_120K_1112": [
        ("240-510",   240.0,  505.0, "Neg_Eppendorf-E27-BX_MS1_Res120K_mz240-510_Rep01_20241112.raw"),
        ("500-760",   505.0,  755.0, "Neg_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241112.raw"),
        ("750-1010",  755.0, 1005.0, "Neg_Eppendorf-E27-BX_MS1_Res120K_mz750-1010_Rep01_20241112.raw"),
        ("1000-1375",1005.0, 1375.5, "Neg_Eppendorf-E27-BX_MS1_Res120K_mz1000-1375_Rep01_20241112.raw"),
    ],
    "Neg_E30_Win_120K_1113": [
        ("240-510",   240.0,  505.0, "Neg_Eppendorf-E30-BX_MS1_Res120K_mz240-510_Rep01_20241113.raw"),
        ("500-760",   505.0,  755.0, "Neg_Eppendorf-E30-BX_MS1_Res120K_mz500-760_Rep01_20241113.raw"),
        ("750-1010",  755.0, 1005.0, "Neg_Eppendorf-E30-BX_MS1_Res120K_mz750-1010_Rep01_20241113.raw"),
        ("1000-1375",1005.0, 1375.5, "Neg_Eppendorf-E30-BX_MS1_Res120K_mz1000-1375_Rep01_20241113.raw"),
    ],
}


def extract_features_one_file(raw_filename):
    cache_path = os.path.join(CACHE_DIR, raw_filename.replace(".raw", ".parquet"))
    if os.path.exists(cache_path):
        df = pd.read_parquet(cache_path)
        return raw_filename, len(df), 0.0, True

    t0 = time.time()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
    from thermo_exploris_raw_helper import open_raw, get_centroid_arrays
    import pyopenms as oms

    raw_path = os.path.join(RAW_DIR, raw_filename)
    raw = open_raw(raw_path)
    try:
        hdr = raw.RunHeaderEx
        n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
        exp = oms.MSExperiment()
        for s in range(n1, n2 + 1):
            rt_s = float(raw.RetentionTimeFromScanNumber(s)) * 60.0
            if rt_s < 20.0 or rt_s > 1560.0:  # 0.33 to 26.0 min (covers full chromatographic elution)
                continue
            mzs, ints = get_centroid_arrays(raw, s)
            if len(mzs) == 0:
                continue
            # Exclude persistent Exploris 240 electronic RF spike & sidebands [226.68, 226.92] Da
            mask = (ints >= 5000.0) & ~((mzs >= 226.68) & (mzs <= 226.92))
            if not np.any(mask):
                continue
            spec = oms.MSSpectrum()
            spec.setRT(rt_s)
            spec.setMSLevel(1)
            spec.set_peaks((mzs[mask], ints[mask]))
            exp.addSpectrum(spec)
    finally:
        raw.Dispose()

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
        area = float(tr.computePeakArea())
        apex = float(tr.getMaxIntensity(False))
        if apex < 1e4:
            continue
        rows.append({
            "mz": float(tr.getCentroidMZ()),
            "rt_min": float(tr.getCentroidRT()) / 60.0,
            "area": area,
            "height": apex,
            "fwhm_s": float(tr.getFWHM()),
            "n_pts": int(tr.getSize()),
            "source_file": raw_filename,
        })

    df = pd.DataFrame(rows)
    df.to_parquet(cache_path, index=False)
    return raw_filename, len(df), time.time() - t0, False


def stitch_set(set_name, entries):
    parts = []
    for win_label, lo_mz, hi_mz, fn in entries:
        df = pd.read_parquet(os.path.join(CACHE_DIR, fn.replace(".raw", ".parquet")))
        sub = df[(df["mz"] >= lo_mz) & (df["mz"] < hi_mz)].copy()
        sub["window"] = win_label
        sub["set_name"] = set_name
        parts.append(sub)
    if not parts:
        return pd.DataFrame(), 0
    full = pd.concat(parts, ignore_index=True)

    # Deduplicate any cross-window boundary jitter (within 10 ppm & 0.20 min across different windows)
    full = full.sort_values("height", ascending=False).reset_index(drop=True)
    mzs = full["mz"].values
    rts = full["rt_min"].values
    wins = full["window"].values
    keep = np.ones(len(full), dtype=bool)
    n_dups = 0
    # Only need to check features near cutpoints or everywhere via sorted m/z index
    order = np.argsort(mzs)
    sorted_mzs = mzs[order]
    for i in range(len(full)):
        if not keep[i]:
            continue
        m = mzs[i]
        tol = m * 10e-6
        lo = np.searchsorted(sorted_mzs, m - tol, side="left")
        hi = np.searchsorted(sorted_mzs, m + tol, side="right")
        for k in range(lo, hi):
            j = order[k]
            if j <= i or not keep[j]:
                continue
            if wins[j] != wins[i] and abs(rts[j] - rts[i]) <= 0.20:
                keep[j] = False
                n_dups += 1

    stitched = full[keep].sort_values(["mz", "rt_min"]).reset_index(drop=True)
    return stitched, n_dups


def align_sets(set_dfs, prefix, mz_tol_ppm=8.0, rt_tol_min=0.25):
    """Greedy intensity-seeded alignment across stitched MS1 sets."""
    all_rows = []
    set_names = list(set_dfs.keys())
    for sname, df in set_dfs.items():
        d = df.copy()
        d["set_name"] = sname
        all_rows.append(d)
    comb = pd.concat(all_rows, ignore_index=True)
    comb = comb.sort_values("height", ascending=False).reset_index(drop=True)

    mzs = comb["mz"].values
    rts = comb["rt_min"].values
    heights = comb["height"].values
    areas = comb["area"].values
    snames = comb["set_name"].values
    wins = comb["window"].values

    order = np.argsort(mzs)
    sorted_mzs = mzs[order]
    used = np.zeros(len(comb), dtype=bool)

    aligned = []
    fid_counter = 0
    for i in range(len(comb)):
        if used[i]:
            continue
        m0, r0 = mzs[i], rts[i]
        tol = m0 * mz_tol_ppm * 1e-6
        lo = np.searchsorted(sorted_mzs, m0 - tol, side="left")
        hi = np.searchsorted(sorted_mzs, m0 + tol, side="right")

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

        fid_counter += 1
        rec = {
            "feature_id": f"{prefix}{fid_counter:05d}",
            "mz": round(mz_mean, 6),
            "rt_min": round(rt_mean, 4),
            "mz_sd_ppm": round(mz_sd_ppm, 3),
            "rt_sd_min": round(rt_sd, 4),
            "n_sets": len(idxs),
            "max_height": round(float(np.max(w_h)), 1),
            "max_area": round(float(np.max(areas[idxs])), 1),
            "window": wins[i],
            "blank_status": "NO_PAIRED_NOV2024_BLANKS",
        }
        for sn in set_names:
            if sn in members:
                j = members[sn]
                rec[f"height_{sn}"] = round(float(heights[j]), 1)
                rec[f"area_{sn}"] = round(float(areas[j]), 1)
                rec[f"rt_{sn}"] = round(float(rts[j]), 4)
            else:
                rec[f"height_{sn}"] = 0.0
                rec[f"area_{sn}"] = 0.0
                rec[f"rt_{sn}"] = np.nan
        aligned.append(rec)

    adf = pd.DataFrame(aligned).sort_values(["mz", "rt_min"]).reset_index(drop=True)
    return adf


def compare_two_sets(df_a, df_b, name_a, name_b, mz_lo=250.0, mz_hi=1440.0, mz_tol_ppm=8.0, rt_tol_min=0.20):
    a = df_a[(df_a["mz"] >= mz_lo) & (df_a["mz"] <= mz_hi)].reset_index(drop=True)
    b = df_b[(df_b["mz"] >= mz_lo) & (df_b["mz"] <= mz_hi)].reset_index(drop=True)
    bmz = b["mz"].values
    brt = b["rt_min"].values
    bh = b["height"].values
    ba = b["area"].values
    ord_b = np.argsort(bmz)
    sbmz = bmz[ord_b]

    matched_a = 0
    h_ratios = []
    a_ratios = []
    ppm_diffs = []
    for _, r in a.iterrows():
        m = r["mz"]
        tol = m * mz_tol_ppm * 1e-6
        lo = np.searchsorted(sbmz, m - tol, side="left")
        hi = np.searchsorted(sbmz, m + tol, side="right")
        best_j = -1
        best_h = -1.0
        for k in range(lo, hi):
            j = ord_b[k]
            if abs(brt[j] - r["rt_min"]) <= rt_tol_min and bh[j] > best_h:
                best_h = bh[j]
                best_j = j
        if best_j >= 0:
            matched_a += 1
            h_ratios.append(r["height"] / bh[best_j])
            if ba[best_j] > 0:
                a_ratios.append(r["area"] / ba[best_j])
            ppm_diffs.append((m - bmz[best_j]) / bmz[best_j] * 1e6)

    return {
        "comparison": f"{name_a}_vs_{name_b}",
        "mz_band": f"{mz_lo:.0f}-{mz_hi:.0f}",
        f"n_{name_a}": len(a),
        f"n_{name_b}": len(b),
        "n_matched": matched_a,
        f"pct_{name_a}_in_{name_b}": round(matched_a / max(len(a), 1) * 100.0, 2),
        f"pct_{name_b}_in_{name_a}": round(matched_a / max(len(b), 1) * 100.0, 2),
        "median_height_ratio_A_over_B": round(float(np.median(h_ratios)), 3) if h_ratios else np.nan,
        "median_area_ratio_A_over_B": round(float(np.median(a_ratios)), 3) if a_ratios else np.nan,
        "median_ppm_A_minus_B": round(float(np.median(ppm_diffs)), 3) if ppm_diffs else np.nan,
    }


def main():
    t0 = time.time()
    all_files = []
    for entries in MS1_SETS.values():
        for _, _, _, fn in entries:
            if fn not in all_files:
                all_files.append(fn)

    print(f"Step 2: Extracting MS1 features for {len(all_files)} Exploris .raw files (max_workers=2)...", flush=True)
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(extract_features_one_file, fn): fn for fn in all_files}
        done = 0
        for fut in as_completed(futs):
            fn, nf, dt, cached = fut.result()
            done += 1
            tag = "CACHED" if cached else f"{dt:5.1f}s"
            print(f"  [{done:2d}/{len(all_files)}] ({tag}) {fn[:60]:60s} features={nf:5d}", flush=True)

    print("\nStitching windowed & full-range sets...", flush=True)
    stitched = {}
    stitch_summary = []
    for sname, entries in MS1_SETS.items():
        df, n_dups = stitch_set(sname, entries)
        stitched[sname] = df
        df.to_parquet(os.path.join(OUT_DIR, f"stitched_{sname}.parquet"), index=False)
        stitch_summary.append({
            "set_name": sname,
            "n_files": len(entries),
            "n_features": len(df),
            "n_boundary_dups_removed": n_dups,
            "mz_min": round(float(df["mz"].min()), 4) if len(df) else np.nan,
            "mz_max": round(float(df["mz"].max()), 4) if len(df) else np.nan,
        })
        print(f"  {sname:28s}: {len(df):6d} features (boundary dups removed={n_dups})", flush=True)

    # Align Pos Res120K windowed (E27_1115 + E27_1112 + E30_1112)
    pos_align_in = {
        "E27_1115": stitched["Pos_E27_Win_120K_1115"],
        "E27_1112": stitched["Pos_E27_Win_120K_1112"],
        "E30_1112": stitched["Pos_E30_Win_120K_1112"],
    }
    pos_aligned = align_sets(pos_align_in, prefix="EP", mz_tol_ppm=8.0, rt_tol_min=0.30)
    pos_aligned["in_E27"] = (pos_aligned["height_E27_1115"] > 0) | (pos_aligned["height_E27_1112"] > 0)
    pos_aligned["in_E30"] = pos_aligned["height_E30_1112"] > 0
    pos_aligned["in_both_E27_E30"] = pos_aligned["in_E27"] & pos_aligned["in_E30"]
    pos_aligned.to_parquet(os.path.join(OUT_DIR, "exploris_pos_aligned_ms1.parquet"), index=False)
    pos_aligned.to_csv(os.path.join(OUT_DIR, "exploris_pos_aligned_ms1.csv"), index=False)

    # Align Neg Res120K windowed (E27_1112 + E30_1113)
    neg_align_in = {
        "E27_1112": stitched["Neg_E27_Win_120K_1112"],
        "E30_1113": stitched["Neg_E30_Win_120K_1113"],
    }
    neg_aligned = align_sets(neg_align_in, prefix="EN", mz_tol_ppm=8.0, rt_tol_min=0.30)
    neg_aligned["in_E27"] = neg_aligned["height_E27_1112"] > 0
    neg_aligned["in_E30"] = neg_aligned["height_E30_1113"] > 0
    neg_aligned["in_both_E27_E30"] = neg_aligned["in_E27"] & neg_aligned["in_E30"]
    neg_aligned.to_parquet(os.path.join(OUT_DIR, "exploris_neg_aligned_ms1.parquet"), index=False)
    neg_aligned.to_csv(os.path.join(OUT_DIR, "exploris_neg_aligned_ms1.csv"), index=False)

    # Comparisons: Windowed vs FullRange, Res120K vs Res45K (same day 2024-11-15 E27!)
    comps = [
        compare_two_sets(stitched["Pos_E27_Win_120K_1115"], stitched["Pos_E27_Full150_120K_1115"], "Win120K", "Full150_120K", 160, 1440),
        compare_two_sets(stitched["Pos_E27_Win_120K_1115"], stitched["Pos_E27_Full250_120K_1115"], "Win120K", "Full250_120K", 250, 1440),
        compare_two_sets(stitched["Pos_E27_Win_45K_1115"],  stitched["Pos_E27_Full150_45K_1115"],  "Win45K",  "Full150_45K",  160, 1440),
        compare_two_sets(stitched["Pos_E27_Win_45K_1115"],  stitched["Pos_E27_Full250_45K_1115"],  "Win45K",  "Full250_45K",  250, 1440),
        compare_two_sets(stitched["Pos_E27_Win_120K_1115"], stitched["Pos_E27_Win_45K_1115"],      "Win120K", "Win45K",       160, 1440),
        compare_two_sets(stitched["Pos_E27_Full150_120K_1115"], stitched["Pos_E27_Full150_45K_1115"], "Full150_120K", "Full150_45K", 150, 1500),
    ]
    # Also check per-band Win120K vs Full250_120K sensitivity
    for lo, hi in [(250, 505), (505, 755), (755, 1005), (1005, 1255), (1255, 1440)]:
        comps.append(compare_two_sets(stitched["Pos_E27_Win_120K_1115"], stitched["Pos_E27_Full250_120K_1115"], "Win120K", "Full250_120K", lo, hi))

    comp_df = pd.DataFrame(comps)
    comp_df.to_csv(os.path.join(OUT_DIR, "windowed_vs_fullrange_res_comparison.csv"), index=False)

    # Check gap coverage in Full150_120K (mz 212-219 and 1440-1500)
    f150 = stitched["Pos_E27_Full150_120K_1115"]
    n_gap_212_219 = int(((f150["mz"] >= 212.0) & (f150["mz"] < 219.0)).sum())
    n_gap_1440_1500 = int(((f150["mz"] > 1440.0) & (f150["mz"] <= 1500.0)).sum())
    n_win_212_219 = int(((stitched["Pos_E27_Win_120K_1115"]["mz"] >= 212.0) & (stitched["Pos_E27_Win_120K_1115"]["mz"] < 219.0)).sum())

    summary = {
        "runtime_sec": round(time.time() - t0, 1),
        "stitch_summary": stitch_summary,
        "pos_aligned_total": len(pos_aligned),
        "pos_aligned_in_E27": int(pos_aligned["in_E27"].sum()),
        "pos_aligned_in_E30": int(pos_aligned["in_E30"].sum()),
        "pos_aligned_in_both": int(pos_aligned["in_both_E27_E30"].sum()),
        "pos_aligned_3of3": int((pos_aligned["n_sets"] == 3).sum()),
        "pos_3of3_med_mz_sd_ppm": round(float(pos_aligned.loc[pos_aligned["n_sets"] == 3, "mz_sd_ppm"].median()), 3),
        "pos_3of3_med_rt_sd_min": round(float(pos_aligned.loc[pos_aligned["n_sets"] == 3, "rt_sd_min"].median()), 4),
        "neg_aligned_total": len(neg_aligned),
        "neg_aligned_in_E27": int(neg_aligned["in_E27"].sum()),
        "neg_aligned_in_E30": int(neg_aligned["in_E30"].sum()),
        "neg_aligned_in_both": int(neg_aligned["in_both_E27_E30"].sum()),
        "neg_2of2_med_mz_sd_ppm": round(float(neg_aligned.loc[neg_aligned["n_sets"] == 2, "mz_sd_ppm"].median()), 3),
        "neg_2of2_med_rt_sd_min": round(float(neg_aligned.loc[neg_aligned["n_sets"] == 2, "rt_sd_min"].median()), 4),
        "pos_windowed_gap_212_219_features": n_win_212_219,
        "pos_full150_in_212_219_features": n_gap_212_219,
        "pos_full150_in_1440_1500_features": n_gap_1440_1500,
        "blank_availability": "NONE for Nov 2024 (only 17 Pos-only Apr 2026 Blank-CheviD files exist, 17 months later, 31-min gradient, IPA95 vs IPA87)",
    }
    with open(os.path.join(OUT_DIR, "step2_ms1_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== STEP 2 SUMMARY ({time.time()-t0:.1f}s) ===")
    print(f"Pos Aligned: {len(pos_aligned)} total | E27={summary['pos_aligned_in_E27']} | E30={summary['pos_aligned_in_E30']} | E27∩E30={summary['pos_aligned_in_both']} | 3/3={summary['pos_aligned_3of3']} (med mz_sd={summary['pos_3of3_med_mz_sd_ppm']} ppm, rt_sd={summary['pos_3of3_med_rt_sd_min']} min)")
    print(f"Neg Aligned: {len(neg_aligned)} total | E27={summary['neg_aligned_in_E27']} | E30={summary['neg_aligned_in_E30']} | E27∩E30={summary['neg_aligned_in_both']} (med mz_sd={summary['neg_2of2_med_mz_sd_ppm']} ppm, rt_sd={summary['neg_2of2_med_rt_sd_min']} min)")
    print(f"Pos gap 212-219 Da: Win120K={n_win_212_219}, Full150_120K={n_gap_212_219} | 1440-1500 Da: Full150_120K={n_gap_1440_1500}")
    print("\nWindowed vs FullRange & Res120K vs Res45K:")
    print(comp_df.to_string(index=False))


if __name__ == "__main__":
    main()
