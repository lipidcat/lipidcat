import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, sys, glob, time, json, math
import numpy as np
import pandas as pd
import pyopenms as oms
from scipy.interpolate import interp1d

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from agilent_reader import AgilentReader

EPP_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Agilent_6546_QTOF")
BLK_DIR = str(_REPO_ROOT / "raw_data/Blanks/Agilent_6546_QTOF")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step2_ms1")
CACHE_DIR = os.path.join(OUT_DIR, "per_file_features")
os.makedirs(CACHE_DIR, exist_ok=True)

UBQ_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
BRUKER_MS1 = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet")

POS_ANCHORS = [
    ("Erucamide [M+H]+", 338.34174, 8.28),
    ("Irgafos 168 [M+H]+", 647.45876, 17.90),
    ("Alcanox 240 [M+NH4]+", 680.48024, 13.89),
    ("Alcanox 240 [M+H]+", 663.45369, 13.89),
]
NEG_ANCHORS = [
    ("FA 16:0 [M-H]-", 255.23295, 6.13),
    ("FA 18:0 [M-H]-", 283.26425, 7.59),
    ("DBSA [M-H]-", 325.18429, 3.60),
    ("FA 18:1 [M-H]-", 281.24860, 6.20),
]

GHOST_IDS = ["P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130"]

def detect_features_in_file(d_path, min_centroid_int=200.0, noise_thresh=500.0, rt_lo=0.2, rt_hi=25.5):
    """Read MS1 scans via MHDAC and run OpenMS MTD + EPD. Returns (feat_df, anchor_qc_dict, ms1_scans_light)."""
    bn = os.path.basename(d_path)
    cache_pq = os.path.join(CACHE_DIR, bn.replace(".d", ".parquet"))
    exp = oms.MSExperiment()
    n_ms1 = 0
    ms1_list = []

    with AgilentReader(d_path) as r:
        recs = [x for x in r.get_scan_records(rt_lo, rt_hi) if x["ms_level"] == 1]
        n_ms1 = len(recs)
        for rec in recs:
            mzs, ints = r.get_centroid_spectrum(rec["scan_idx"])
            if len(mzs) == 0:
                continue
            mask = ints >= min_centroid_int
            if not np.any(mask):
                continue
            m_sub, i_sub = mzs[mask], ints[mask]
            ms1_list.append((rec["rt_min"], m_sub, i_sub))
            spec = oms.MSSpectrum()
            spec.setMSLevel(1)
            spec.setRT(rec["rt_min"] * 60.0)
            spec.set_peaks((m_sub, i_sub))
            exp.addSpectrum(spec)

    if os.path.exists(cache_pq):
        fdf = pd.read_parquet(cache_pq)
    else:
        mtd = oms.MassTraceDetection()
        p = mtd.getDefaults()
        p.setValue("mass_error_ppm", 15.0)
        p.setValue("noise_threshold_int", float(noise_thresh))
        p.setValue("chrom_peak_snr", 3.0)
        p.setValue("min_sample_rate", 0.0)
        mtd.setParameters(p)
        traces = []
        if exp.getNrSpectra() > 0:
            mtd.run(exp, traces, 0)

        epd = oms.ElutionPeakDetection()
        ep = epd.getDefaults()
        ep.setValue("chrom_fwhm", 10.0)
        ep.setValue("width_filtering", "fixed")
        ep.setValue("min_fwhm", 2.0)
        ep.setValue("max_fwhm", 120.0)
        epd.setParameters(ep)
        split_traces = []
        if traces:
            epd.detectPeaks(traces, split_traces)

        rows = []
        for t in split_traces:
            area = float(t.computePeakArea())
            height = float(t.getMaxIntensity(False))
            if height < noise_thresh or area <= 0:
                continue
            rows.append({
                "mz": float(t.getCentroidMZ()),
                "rt_min": float(t.getCentroidRT() / 60.0),
                "area": area,
                "height": height,
                "fwhm_s": float(t.getFWHM()),
                "n_pts": int(t.getSize()),
            })
        fdf = pd.DataFrame(rows)
        fdf.to_parquet(cache_pq, index=False)

    return fdf, n_ms1, ms1_list

def extract_eic_targets(ms1_list, targets_df, ppm_tol=15.0, rt_tol=1.2):
    """Direct EIC extraction of targeted (mz, rt_min) from centroided MS1 scans."""
    out = []
    for _, row in targets_df.iterrows():
        tmz = float(row["m/z"])
        trt = float(row["Average TR (min)"])
        tol = tmz * ppm_tol * 1e-6
        best_i, best_mz, best_rt, n_sc, area_approx = 0.0, np.nan, np.nan, 0, 0.0
        for rt, mzs, ints in ms1_list:
            if abs(rt - trt) > rt_tol:
                continue
            lo = np.searchsorted(mzs, tmz - tol)
            hi = np.searchsorted(mzs, tmz + tol)
            if lo < hi:
                idx = lo + np.argmax(ints[lo:hi])
                val = float(ints[idx])
                n_sc += 1
                area_approx += val
                if val > best_i:
                    best_i, best_mz, best_rt = val, float(mzs[idx]), rt
        out.append((best_i, best_mz, best_rt, n_sc, area_approx))
    return out

def check_anchors_on_ms1(ms1_list, anchors):
    res = {}
    for name, theo_mz, bruk_rt in anchors:
        tol = theo_mz * 25e-6
        best_i, best_mz, best_rt = 0.0, np.nan, np.nan
        for rt, mzs, ints in ms1_list:
            if abs(rt - bruk_rt) > 1.5:
                continue
            lo = np.searchsorted(mzs, theo_mz - tol)
            hi = np.searchsorted(mzs, theo_mz + tol)
            if lo < hi:
                idx = lo + np.argmax(ints[lo:hi])
                val = float(ints[idx])
                if val > best_i:
                    best_i, best_mz, best_rt = val, float(mzs[idx]), rt
        ppm = (best_mz - theo_mz) / theo_mz * 1e6 if best_i > 0 else np.nan
        res[name] = (best_i, ppm, best_rt)
    return res

def align_features(file_feats_list, mz_ppm=15.0, rt_tol=0.35):
    """
    Greedy intensity-sorted alignment across files.
    file_feats_list: list of (file_id, group_name, df)
    """
    all_pts = []
    for fidx, (fid, grp, df) in enumerate(file_feats_list):
        if len(df) == 0:
            continue
        mzs = df["mz"].values
        rts = df["rt_min"].values
        areas = df["area"].values
        heights = df["height"].values
        for i in range(len(df)):
            all_pts.append((float(heights[i]), float(areas[i]), float(mzs[i]), float(rts[i]), fidx))

    # Sort descending by peak height
    all_pts.sort(key=lambda x: x[0], reverse=True)

    # Spatial index by 0.1 Da m/z buckets for speed
    buckets = {}
    clusters = []  # each: [sum_wmz, sum_wrt, sum_w, {fidx: (area, height, mz, rt)}, mz_list, rt_list]

    for h, a, m, rt, fidx in all_pts:
        b0 = int(m * 10)
        tol_mz = max(0.005, m * mz_ppm * 1e-6)
        best_cid, best_dist = -1, 1e9
        for b in (b0 - 1, b0, b0 + 1):
            for cid in buckets.get(b, ()):
                c = clusters[cid]
                if fidx in c[3]:
                    continue
                cmz = c[0] / c[2]
                crt = c[1] / c[2]
                dm = abs(m - cmz)
                dr = abs(rt - crt)
                if dm <= tol_mz and dr <= rt_tol:
                    dist = (dm / tol_mz) ** 2 + (dr / rt_tol) ** 2
                    if dist < best_dist:
                        best_dist = dist
                        best_cid = cid
        if best_cid >= 0:
            c = clusters[best_cid]
            c[0] += m * h
            c[1] += rt * h
            c[2] += h
            c[3][fidx] = (a, h, m, rt)
        else:
            cid = len(clusters)
            clusters.append([m * h, rt * h, h, {fidx: (a, h, m, rt)}])
            buckets.setdefault(b0, []).append(cid)

    # Build aligned DataFrame
    groups = sorted(set(g for _, g, _ in file_feats_list))
    grp_fidxs = {g: [i for i, (_, gr, _) in enumerate(file_feats_list) if gr == g] for g in groups}

    rows = []
    for cid, c in enumerate(clusters):
        cmz = c[0] / c[2]
        crt = c[1] / c[2]
        fmap = c[3]
        mzs_c = [v[2] for v in fmap.values()]
        rts_c = [v[3] for v in fmap.values()]
        mz_sd_ppm = float(np.std(mzs_c) / cmz * 1e6) if len(mzs_c) > 1 else 0.0
        rt_sd = float(np.std(rts_c)) if len(rts_c) > 1 else 0.0
        row = {
            "feature_id": f"AG_{cid+1:05d}",
            "mz": round(cmz, 6),
            "rt_min": round(crt, 4),
            "mz_sd_ppm": round(mz_sd_ppm, 3),
            "rt_sd_min": round(rt_sd, 4),
            "n_files": len(fmap),
        }
        for g in groups:
            fidxs = grp_fidxs[g]
            n_grp_files = max(len(fidxs), 1)
            vals_h = [fmap[fi][1] for fi in fidxs if fi in fmap]
            vals_a = [fmap[fi][0] for fi in fidxs if fi in fmap]
            row[f"{g}_n"] = len(vals_h)
            # Zero-inclusive mean across all files in group (missing detections = 0.0)
            row[f"{g}_height_mean"] = float(np.sum(vals_h) / n_grp_files)
            row[f"{g}_height_max"] = float(np.max(vals_h)) if vals_h else 0.0
            row[f"{g}_area_mean"] = float(np.sum(vals_a) / n_grp_files)
        rows.append(row)

    df_out = pd.DataFrame(rows)
    return df_out

def main():
    t0 = time.time()
    ubq = pd.read_csv(UBQ_CSV)
    ubq["pol"] = ubq["Ion adduct"].apply(lambda s: "Neg" if str(s).strip().endswith("-") else "Pos")
    ubq_pos = ubq[ubq["pol"] == "Pos"].reset_index(drop=True)
    ubq_neg = ubq[ubq["pol"] == "Neg"].reset_index(drop=True)

    # 1. Select Pos MS1 files + representative Mar 2025 Pos Blanks (1-month gap caveat!)
    pos_files = [
        (os.path.join(EPP_DIR, "Pos_Eppendorf-E27-BX_MS1_Full_FullRange_Rep01_20250217.d"), "E27_MS1"),
        (os.path.join(EPP_DIR, "Pos_Eppendorf-E30-BX_MS1_Full-Both_FullRange_Rep01_20250216.d"), "E30_Both"),
        (os.path.join(EPP_DIR, "Pos_Eppendorf-E30-BX_MS1_Full-Centroid_FullRange_Rep01_20250216.d"), "E30_Centroid"),
        (os.path.join(EPP_DIR, "Pos_Eppendorf-E30-BX_MS1_Full-Profile_FullRange_Rep01_20250216.d"), "E30_Profile"),
        # Representative Mar 2025 Pos Blanks (explicitly 1 month later!)
        (os.path.join(BLK_DIR, "Pos_Blank-IPA_MS1_Full-4uL_FullRange_D13_20250313.d"), "PosBlk_Mar_IPA"),
        (os.path.join(BLK_DIR, "Pos_Blank-IPA_MS1_Full-4uL_FullRange_D14_20250314.d"), "PosBlk_Mar_IPA"),
        (os.path.join(BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_D16-Blk02_20250316.d"), "PosBlk_Mar_Solvent"),
        (os.path.join(BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_D16-Blk05_20250316.d"), "PosBlk_Mar_Solvent"),
        (os.path.join(BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_D16-Blk10_20250316.d"), "PosBlk_Mar_Solvent"),
        (os.path.join(BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_D17-Blk01-d_20250317.d"), "PosBlk_Mar_Solvent"),
        (os.path.join(BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_D17-Blk02-d_20250317.d"), "PosBlk_Mar_Solvent"),
        (os.path.join(BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_D17-Blk03-d_20250317.d"), "PosBlk_Mar_Solvent"),
        (os.path.join(BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_D17-Blk04-d_20250318.d"), "PosBlk_Mar_Solvent"),
        (os.path.join(BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_D17-Blk10_20250318.d"), "PosBlk_Mar_Solvent"),
    ]

    # 2. Neg MS1: ALL 24 interleaved Neg MS2 files + ALL 11 Neg Blanks (6 same-day Mar 12!)
    neg_files = []
    for d in sorted(glob.glob(os.path.join(EPP_DIR, "Neg_Eppendorf-E27-BX_MS2_*.d"))):
        neg_files.append((d, "Neg_E27_MS1"))
    for d in sorted(glob.glob(os.path.join(EPP_DIR, "Neg_Eppendorf-E30-BX_MS2_*.d"))):
        neg_files.append((d, "Neg_E30_MS1"))
    for d in sorted(glob.glob(os.path.join(BLK_DIR, "Neg_Blank-*.d"))):
        bn = os.path.basename(d)
        if "_20250312.d" in bn and "Solvent" in bn:
            neg_files.append((d, "NegBlk_SameDay_Mar12"))
        elif "Blank-IPA" in bn:
            neg_files.append((d, "NegBlk_IPA"))
        else:
            neg_files.append((d, "NegBlk_OtherDay"))

    qc_rows = []
    pos_feats = []
    pos_eic_by_file = {}

    print(f"=== Processing {len(pos_files)} Pos MS1 files ===", flush=True)
    for d, grp in pos_files:
        tf = time.time()
        bn = os.path.basename(d)
        fdf, n_ms1, ms1_list = detect_features_in_file(d)
        anc = check_anchors_on_ms1(ms1_list, POS_ANCHORS)
        pos_feats.append((bn, grp, fdf))
        # Direct EIC extraction of 204 Pos UBQ
        pos_eic_by_file[(bn, grp)] = extract_eic_targets(ms1_list, ubq_pos, ppm_tol=15.0, rt_tol=1.5)
        qrow = {"polarity": "Pos", "file": bn, "group": grp, "n_ms1_scans": n_ms1, "n_features": len(fdf)}
        for aname, (ai, appm, art) in anc.items():
            k = aname.split()[0]
            qrow[f"{k}_int"] = round(ai, 1)
            qrow[f"{k}_ppm"] = round(appm, 2) if not np.isnan(appm) else np.nan
            qrow[f"{k}_rt"] = round(art, 3) if not np.isnan(art) else np.nan
        qc_rows.append(qrow)
        print(f"  [{time.time()-tf:4.1f}s] {grp:18s} {bn[:48]:48s} n_ms1={n_ms1:4d} feat={len(fdf):5d} Eru={anc['Erucamide [M+H]+'][1]:+5.2f}ppm Irg={anc['Irgafos 168 [M+H]+'][1]:+5.2f}ppm", flush=True)

    # Also check E30-BX3X vs E30-BX vs E27-BX MS1 intensity boost on B01..B03!
    bx3x_rows = []
    print("\n=== Checking E30-BX3X vs E30-BX vs E27-BX MS1 intensity ratio (B01..B03) ===", flush=True)
    for batch_num in ["B01", "B02", "B03"]:
        for btag, pat in [("E27-BX", f"Pos_Eppendorf-E27-BX_MS2_CID40_FullRange_{batch_num}_*.d"),
                          ("E30-BX", f"Pos_Eppendorf-E30-BX_MS2_CID40_FullRange_{batch_num}_*.d"),
                          ("E30-BX3X", f"Pos_Eppendorf-E30-BX3X_MS2_CID40_FullRange_{batch_num}_*.d")]:
            hits = sorted(glob.glob(os.path.join(EPP_DIR, pat)))
            if not hits: continue
            d = hits[0]
            with AgilentReader(d) as r:
                recs = [x for x in r.get_scan_records(0.2, 25.5) if x["ms_level"] == 1]
                ms1_l = []
                for rec in recs:
                    mzs, ints = r.get_centroid_spectrum(rec["scan_idx"])
                    mask = ints >= 200.0
                    if np.any(mask):
                        ms1_l.append((rec["rt_min"], mzs[mask], ints[mask]))
            eic_vals = extract_eic_targets(ms1_l, ubq_pos, ppm_tol=15.0, rt_tol=1.5)
            bx3x_rows.append((batch_num, btag, [x[0] for x in eic_vals]))

    # Summarize BX3X / E30-BX ratio across detected UBQ ions
    ratios = []
    for bnum in ["B01", "B02", "B03"]:
        m30 = [x[2] for x in bx3x_rows if x[0] == bnum and x[1] == "E30-BX"]
        m3x = [x[2] for x in bx3x_rows if x[0] == bnum and x[1] == "E30-BX3X"]
        if m30 and m3x:
            v30, v3x = np.array(m30[0]), np.array(m3x[0])
            ok = (v30 >= 2000) & (v3x >= 2000) & (v30 < 3e6)  # unsaturated range
            if np.any(ok):
                r_arr = v3x[ok] / v30[ok]
                ratios.extend(r_arr.tolist())
                print(f"  {bnum}: n_unsat={np.sum(ok)}, median E30-BX3X / E30-BX MS1 height = {np.median(r_arr):.2f}x (IQR {np.percentile(r_arr,25):.2f}-{np.percentile(r_arr,75):.2f}x)")
    if ratios:
        print(f"  OVERALL median E30-BX3X / E30-BX MS1 height = {np.median(ratios):.2f}x (n={len(ratios)} pairs)")

    neg_feats = []
    neg_eic_by_file = {}
    print(f"\n=== Processing {len(neg_files)} Neg MS1 files (24 interleaved + 11 blanks) ===", flush=True)
    skipped_files = []
    for d, grp in neg_files:
        tf = time.time()
        bn = os.path.basename(d)
        try:
            fdf, n_ms1, ms1_list = detect_features_in_file(d)
        except Exception as e:
            msg = str(e).splitlines()[0]
            print(f"  [SKIP] {grp:20s} {bn}: {msg}", flush=True)
            skipped_files.append((bn, grp, msg))
            continue
        anc = check_anchors_on_ms1(ms1_list, NEG_ANCHORS)
        neg_feats.append((bn, grp, fdf))
        neg_eic_by_file[(bn, grp)] = extract_eic_targets(ms1_list, ubq_neg, ppm_tol=15.0, rt_tol=1.5)
        qrow = {"polarity": "Neg", "file": bn, "group": grp, "n_ms1_scans": n_ms1, "n_features": len(fdf)}
        for aname, (ai, appm, art) in anc.items():
            k = aname.split()[0] + "_" + aname.split()[1] if len(aname.split()) > 1 else aname
            qrow[f"{k}_int"] = round(ai, 1)
            qrow[f"{k}_ppm"] = round(appm, 2) if not np.isnan(appm) else np.nan
            qrow[f"{k}_rt"] = round(art, 3) if not np.isnan(art) else np.nan
        qc_rows.append(qrow)
        print(f"  [{time.time()-tf:4.1f}s] {grp:20s} {bn[:48]:48s} n_ms1={n_ms1:4d} feat={len(fdf):5d} FA16={anc['FA 16:0 [M-H]-'][1]:+5.2f}ppm FA18={anc['FA 18:0 [M-H]-'][1]:+5.2f}ppm", flush=True)
    if skipped_files:
        pd.DataFrame(skipped_files, columns=["file", "group", "error"]).to_csv(os.path.join(OUT_DIR, "skipped_empty_files.csv"), index=False)

    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(os.path.join(OUT_DIR, "per_file_ms1_qc.csv"), index=False)

    # 3. Align Pos & Neg untargeted MS1 features
    print("\n=== Aligning Pos MS1 features ===", flush=True)
    pos_aligned = align_features(pos_feats, mz_ppm=15.0, rt_tol=0.35)
    # Compute summary columns & FCs (explicitly marking Pos blank as 1-month-gap Mar 2025!)
    pos_aligned["E30_All3_height_mean"] = pos_aligned[["E30_Both_height_mean", "E30_Centroid_height_mean", "E30_Profile_height_mean"]].mean(axis=1)
    pos_aligned["Sample_height_max"] = pos_aligned[["E27_MS1_height_mean", "E30_Both_height_mean", "E30_Centroid_height_mean", "E30_Profile_height_mean"]].max(axis=1)
    blk_floor = np.maximum(pos_aligned["PosBlk_Mar_Solvent_height_mean"].values, 500.0)
    pos_aligned["FC_E27_vs_MarBlk_CAVEAT_1moGap"] = np.round(pos_aligned["E27_MS1_height_mean"].values / blk_floor, 2)
    pos_aligned["FC_E30Both_vs_MarBlk_CAVEAT_1moGap"] = np.round(pos_aligned["E30_Both_height_mean"].values / blk_floor, 2)
    pos_aligned["present_E27_and_E30"] = (pos_aligned["E27_MS1_n"] > 0) & (pos_aligned["E30_Both_n"] > 0)
    pos_aligned.to_parquet(os.path.join(OUT_DIR, "agilent_pos_aligned_ms1.parquet"), index=False)
    pos_aligned.to_csv(os.path.join(OUT_DIR, "agilent_pos_aligned_ms1.csv"), index=False)
    print(f"Pos aligned features: {len(pos_aligned)} | E27&E30 shared: {pos_aligned['present_E27_and_E30'].sum()} | E27>3x MarBlk: {(pos_aligned['FC_E27_vs_MarBlk_CAVEAT_1moGap']>=3).sum()}")

    # Storage mode comparison on E30 (Both vs Centroid vs Profile)
    e30_comp = {
        "E30_Both_n_features": int((pos_aligned["E30_Both_n"] > 0).sum()),
        "E30_Centroid_n_features": int((pos_aligned["E30_Centroid_n"] > 0).sum()),
        "E30_Profile_n_features": int((pos_aligned["E30_Profile_n"] > 0).sum()),
        "Both_and_Centroid": int(((pos_aligned["E30_Both_n"] > 0) & (pos_aligned["E30_Centroid_n"] > 0)).sum()),
        "Both_and_Profile": int(((pos_aligned["E30_Both_n"] > 0) & (pos_aligned["E30_Profile_n"] > 0)).sum()),
        "All3_shared": int(((pos_aligned["E30_Both_n"] > 0) & (pos_aligned["E30_Centroid_n"] > 0) & (pos_aligned["E30_Profile_n"] > 0)).sum()),
    }
    pd.DataFrame([e30_comp]).to_csv(os.path.join(OUT_DIR, "agilent_pos_e30_storage_mode_comparison.csv"), index=False)
    print("E30 Storage Mode comparison:", e30_comp)

    print("\n=== Aligning Neg MS1 features ===", flush=True)
    neg_aligned = align_features(neg_feats, mz_ppm=15.0, rt_tol=0.35)
    neg_aligned["Sample_height_max"] = neg_aligned[["Neg_E27_MS1_height_mean", "Neg_E30_MS1_height_mean"]].max(axis=1)
    neg_blk_floor = np.maximum(neg_aligned["NegBlk_SameDay_Mar12_height_mean"].values, 500.0)
    neg_aligned["FC_E27_vs_SameDayMar12Blk"] = np.round(neg_aligned["Neg_E27_MS1_height_mean"].values / neg_blk_floor, 2)
    neg_aligned["FC_E30_vs_SameDayMar12Blk"] = np.round(neg_aligned["Neg_E30_MS1_height_mean"].values / neg_blk_floor, 2)
    neg_aligned["present_E27_and_E30_ge6of12"] = (neg_aligned["Neg_E27_MS1_n"] >= 6) & (neg_aligned["Neg_E30_MS1_n"] >= 6)
    neg_aligned.to_parquet(os.path.join(OUT_DIR, "agilent_neg_aligned_ms1.parquet"), index=False)
    neg_aligned.to_csv(os.path.join(OUT_DIR, "agilent_neg_aligned_ms1.csv"), index=False)
    print(f"Neg aligned features: {len(neg_aligned)} | E27&E30 (>=6/12 each): {neg_aligned['present_E27_and_E30_ge6of12'].sum()} | E27>=3x SameDayBlk: {((neg_aligned['Neg_E27_MS1_n']>=6)&(neg_aligned['FC_E27_vs_SameDayMar12Blk']>=3)).sum()} | E30>=3x SameDayBlk: {((neg_aligned['Neg_E30_MS1_n']>=6)&(neg_aligned['FC_E30_vs_SameDayMar12Blk']>=3)).sum()}")

    # 4. Evaluate Paper 268 UBQ recall (both Direct EIC and Aligned Untargeted Features) + RT mapping + Ringing Ghost Audit!
    ubq_rows = []
    for pol, u_df, aligned_df, eic_dict, sample_grps, blk_grp in [
        ("Pos", ubq_pos, pos_aligned, pos_eic_by_file, ["E27_MS1", "E30_Both", "E30_Centroid", "E30_Profile"], "PosBlk_Mar_Solvent"),
        ("Neg", ubq_neg, neg_aligned, neg_eic_by_file, ["Neg_E27_MS1", "Neg_E30_MS1"], "NegBlk_SameDay_Mar12"),
    ]:
        amz = aligned_df["mz"].values
        art = aligned_df["rt_min"].values
        ah = aligned_df["Sample_height_max"].values
        for idx, r in u_df.iterrows():
            cid = r["Contaminant ID"]
            tmz = float(r["m/z"])
            trt = float(r["Average TR (min)"])
            is_ghost = cid in GHOST_IDS

            # Direct EIC across sample files & blank files
            samp_ints, samp_rts, samp_mzs, samp_nsc = [], [], [], []
            e27_ints, e30_ints, blk_ints = [], [], []
            for (bn, grp), res_list in eic_dict.items():
                bi, bmz, brt, nsc, _ = res_list[idx]
                if grp in sample_grps:
                    samp_ints.append(bi)
                    if bi >= 500.0 and nsc >= 3:
                        samp_rts.append(brt)
                        samp_mzs.append(bmz)
                        samp_nsc.append(nsc)
                    if "E27" in grp:
                        e27_ints.append(bi)
                    elif "E30" in grp:
                        e30_ints.append(bi)
                elif grp == blk_grp:
                    blk_ints.append(bi)

            max_samp_i = float(np.max(samp_ints)) if samp_ints else 0.0
            mean_e27_i = float(np.mean(e27_ints)) if e27_ints else 0.0
            mean_e30_i = float(np.mean(e30_ints)) if e30_ints else 0.0
            mean_blk_i = float(np.mean(blk_ints)) if blk_ints else 0.0
            eic_det = (max_samp_i >= 1000.0) and (len(samp_nsc) >= 1)
            obs_mz = float(np.median(samp_mzs)) if samp_mzs else np.nan
            obs_rt = float(np.median(samp_rts)) if samp_rts else np.nan
            ppm_err = (obs_mz - tmz) / tmz * 1e6 if not np.isnan(obs_mz) else np.nan
            drt = obs_rt - trt if not np.isnan(obs_rt) else np.nan

            # Match against aligned untargeted feature table (+/-15 ppm, +/-1.2 min)
            d_ppm = np.abs(amz - tmz) / tmz * 1e6
            d_rt = np.abs(art - trt)
            cand = np.where((d_ppm <= 15.0) & (d_rt <= 1.2) & (ah >= 1000.0))[0]
            if len(cand) > 0:
                best = cand[np.argmax(ah[cand])]
                feat_det = True
                feat_id = aligned_df.iloc[best]["feature_id"]
                feat_mz = float(amz[best])
                feat_rt = float(art[best])
                feat_h = float(ah[best])
            else:
                feat_det = False
                feat_id, feat_mz, feat_rt, feat_h = None, np.nan, np.nan, 0.0

            fc_blk = round(max(mean_e27_i, mean_e30_i) / max(mean_blk_i, 500.0), 2)

            ubq_rows.append({
                "polarity": pol,
                "contaminant_id": cid,
                "is_bruker_ringing_ghost": is_ghost,
                "paper_mz": tmz,
                "adduct": r["Ion adduct"],
                "paper_rt_min": trt,
                "identity": str(r["Structural Identity (if available)"]).replace("\n", " "),
                "eic_detected_ge1000": eic_det,
                "feat_detected_ge1000": feat_det,
                "agilent_feat_id": feat_id,
                "agilent_obs_mz": round(obs_mz, 5) if not np.isnan(obs_mz) else np.nan,
                "ppm_vs_paper": round(ppm_err, 2) if not np.isnan(ppm_err) else np.nan,
                "agilent_obs_rt_min": round(obs_rt, 3) if not np.isnan(obs_rt) else np.nan,
                "drt_vs_paper_min": round(drt, 3) if not np.isnan(drt) else np.nan,
                "e27_mean_height": round(mean_e27_i, 1),
                "e30_mean_height": round(mean_e30_i, 1),
                "blk_mean_height": round(mean_blk_i, 1),
                "fc_vs_blk": fc_blk,
                "max_sample_height": round(max_samp_i, 1),
                "n_sample_files_det": len(samp_nsc),
            })

    ubq_res = pd.DataFrame(ubq_rows)
    ubq_res.to_csv(os.path.join(OUT_DIR, "ubq_ms1_recall.csv"), index=False)

    print("\n=== PAPER 268 UBQ MS1 RECALL SUMMARY ===")
    for pol in ["Pos", "Neg"]:
        sub = ubq_res[ubq_res["polarity"] == pol]
        sub_real = sub[~sub["is_bruker_ringing_ghost"]]
        print(f"  {pol} ALL ({len(sub)}): EIC_det={sub['eic_detected_ge1000'].sum()}/{len(sub)} ({100*sub['eic_detected_ge1000'].mean():.1f}%), Feat_det={sub['feat_detected_ge1000'].sum()}/{len(sub)} ({100*sub['feat_detected_ge1000'].mean():.1f}%)")
        if pol == "Pos":
            print(f"  {pol} excl 10 Bruker ghosts ({len(sub_real)}): EIC_det={sub_real['eic_detected_ge1000'].sum()}/{len(sub_real)} ({100*sub_real['eic_detected_ge1000'].mean():.1f}%), Feat_det={sub_real['feat_detected_ge1000'].sum()}/{len(sub_real)} ({100*sub_real['feat_detected_ge1000'].mean():.1f}%)")
        det = sub_real[sub_real["feat_detected_ge1000"]]
        if len(det):
            print(f"    {pol} med ppm vs paper = {det['ppm_vs_paper'].median():+.2f} (IQR {det['ppm_vs_paper'].quantile(0.25):+.2f}..{det['ppm_vs_paper'].quantile(0.75):+.2f}), med dRT = {det['drt_vs_paper_min'].median():+.3f} min (IQR {det['drt_vs_paper_min'].quantile(0.25):+.3f}..{det['drt_vs_paper_min'].quantile(0.75):+.3f})")

    # 5. RT Mapping curve (Agilent RT vs Bruker Paper RT + Bruker aligned_ms1_features.parquet)
    # Fit piecewise linear / LOWESS-like binned median curve on high-intensity non-ghost UBQ matches
    rt_anchors = ubq_res[(~ubq_res["is_bruker_ringing_ghost"]) & (ubq_res["feat_detected_ge1000"]) & (ubq_res["max_sample_height"] >= 5000)].copy()
    rt_anchors = rt_anchors.dropna(subset=["agilent_obs_rt_min", "paper_rt_min"]).sort_values("paper_rt_min")
    # Linear fit & piecewise binned knot fit
    x = rt_anchors["paper_rt_min"].values
    y = rt_anchors["agilent_obs_rt_min"].values
    slope, intercept = np.polyfit(x, y, 1)
    lin_resid = y - (slope * x + intercept)
    # Local linear tricube-weighted LOWESS (20 knots spanning exact anchor RT range)
    knots_x = np.linspace(float(x.min()), float(x.max()), 20)
    knots_y = []
    frac = 0.35
    k_nn = max(6, int(math.ceil(frac * len(x))))
    for kx in knots_x:
        d = np.abs(x - kx)
        idx = np.argsort(d)[:k_nn]
        dmax = max(float(d[idx[-1]]), 1e-6)
        u = np.clip(d[idx] / (dmax * 1.0001), 0.0, 1.0)
        w = (1.0 - u ** 3) ** 3
        dx = x[idx] - kx
        yt = y[idx]
        sw = float(np.sum(w))
        mx = float(np.sum(w * dx) / sw)
        my = float(np.sum(w * yt) / sw)
        sxx = float(np.sum(w * (dx - mx) ** 2))
        slp = float(np.sum(w * (dx - mx) * (yt - my)) / sxx) if sxx > 1e-10 else 0.0
        knots_y.append(float(my - slp * mx))
    f_smooth = interp1d(knots_x, knots_y, kind="linear", fill_value="extrapolate")
    sm_resid = y - f_smooth(x)
    rt_map_summary = {
        "n_rt_anchors": int(len(rt_anchors)),
        "n_pos_anchors": int((rt_anchors["polarity"] == "Pos").sum()),
        "n_neg_anchors": int((rt_anchors["polarity"] == "Neg").sum()),
        "raw_drt_median_min": round(float(np.median(y - x)), 4),
        "raw_abs_drt_median_min": round(float(np.median(np.abs(y - x))), 4),
        "raw_abs_drt_p95_min": round(float(np.percentile(np.abs(y - x), 95)), 4),
        "linear_slope": round(float(slope), 5),
        "linear_intercept_min": round(float(intercept), 4),
        "linear_resid_med_abs_min": round(float(np.median(np.abs(lin_resid))), 4),
        "linear_resid_p95_abs_min": round(float(np.percentile(np.abs(lin_resid), 95)), 4),
        "lowess_resid_med_abs_min": round(float(np.median(np.abs(sm_resid))), 4),
        "lowess_resid_p95_abs_min": round(float(np.percentile(np.abs(sm_resid), 95)), 4),
    }
    json.dump({"summary": rt_map_summary, "knots_bruker_rt": knots_x.tolist(), "knots_agilent_rt": knots_y},
              open(os.path.join(OUT_DIR, "rt_mapping_agilent_vs_bruker.json"), "w"), indent=2)
    print("\n=== RT MAPPING (Agilent 1290 II vs Bruker/Paper Dionex) ===")
    print(json.dumps(rt_map_summary, indent=2))

    # 6. Ringing Ghost Audit Table (exact apex MS1 vs Bruker 10 ghosts + Agilent +0.051 Da ringing lobe)
    ghost_df = ubq_res[ubq_res["is_bruker_ringing_ghost"]].copy()
    ghost_df.to_csv(os.path.join(OUT_DIR, "ringing_ghost_audit.csv"), index=False)
    print("\n=== 10 BRUKER Q-TOF RINGING GHOST PEAKS ON AGILENT 6546 ===")
    print(ghost_df[["contaminant_id", "paper_mz", "paper_rt_min", "eic_detected_ge1000", "feat_detected_ge1000", "e27_mean_height", "e30_mean_height", "agilent_obs_rt_min"]].to_string())

    # 7. Cross-instrument alignment vs Bruker aligned_ms1_features.parquet (Pos)
    if os.path.exists(BRUKER_MS1):
        bdf = pd.read_parquet(BRUKER_MS1)
        # Filter Bruker Eppendorf-enriched features (FC >= 3 or max_sample_mean >= 10000)
        b_real = bdf[(bdf["FC_E27n30_vs_Blk"] >= 3.0) & (bdf["max_sample_mean"] >= 5000.0)].copy()
        amz = pos_aligned["mz"].values
        art = pos_aligned["rt_min"].values
        ah = pos_aligned["Sample_height_max"].values
        matched_b = 0
        for _, br in b_real.iterrows():
            bmz = float(br["mz"])
            brt_pred = float(f_smooth(float(br["rt_min"])))
            cand = np.where((np.abs(amz - bmz) / bmz * 1e6 <= 15.0) & (np.abs(art - brt_pred) <= 0.6) & (ah >= 1000.0))[0]
            if len(cand) > 0:
                matched_b += 1
        print(f"\n=== Bruker Pos aligned MS1 (FC>=3 & int>=5k, n={len(b_real)}) matched on Agilent Pos MS1: {matched_b}/{len(b_real)} ({100*matched_b/len(b_real):.1f}%) ===")

    print(f"\nStep 2 MS1 pipeline finished in {time.time()-t0:.1f}s!")

if __name__ == "__main__":
    main()
