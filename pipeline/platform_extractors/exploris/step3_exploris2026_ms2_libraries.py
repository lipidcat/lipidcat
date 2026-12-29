import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import re
import json
import math
import time
import numpy as np
import pandas as pd

sys.path.insert(0, str(_REPO_ROOT / "pipeline/readers"))
from thermo_exploris_raw_helper import open_raw, get_centroid_arrays

OUT_ROOT = str(_REPO_ROOT / "processed_data/exploration/04_v020_multicontainer/exploris_fisher_axygen")
QC_PATH = os.path.join(OUT_ROOT, "exploris_2026_lockmass_all168_qc.csv")
STEP2_DIR = os.path.join(OUT_ROOT, "step2_ms1")
OUT_DIR = os.path.join(OUT_ROOT, "step3_ms2")
CACHE_DIR = os.path.join(OUT_DIR, "scan_cache")
os.makedirs(CACHE_DIR, exist_ok=True)

# Unified Exploris 240 RF226 electronic pickup notch (covers Apr-2026 226.5955 Da & Nov-2024 226.795 Da)
RF_SPIKE_LO = 226.50
RF_SPIKE_HI = 226.92
# Strict v0.1.3/v0.2.0 Thermo Monoisotopic M/Z guard (blocks false multi-charge -0.33/-0.50 Da jumps)
MONO_MAX_DIFF_DA = 0.05
M59_LO = 59.055
M59_HI = 59.067


def filter_rf_spike(mzs, ints):
    if len(mzs) == 0:
        return mzs, ints, 0
    bad = (mzs >= RF_SPIKE_LO) & (mzs <= RF_SPIKE_HI)
    n_bad = int(np.sum(bad))
    if n_bad == 0:
        return mzs, ints, 0
    return mzs[~bad], ints[~bad], n_bad


def extract_ms2_scans_for_container(qc_sub, container_name):
    """
    Sequentially extract ALL lock-mass-recalibrated MS2 scans + real parent MS1 isolation-window purity
    for a container, caching compactly to parquet.
    """
    cache_path = os.path.join(CACHE_DIR, f"{container_name}_ms2_scans.parquet")
    if os.path.exists(cache_path):
        df = pd.read_parquet(cache_path)
        # Enforce strict v0.1.3/v0.2.0 Thermo Monoisotopic M/Z guard (<= min(0.05 Da, 0.5*iso_w)) on cached scans
        tight_valid = (df["mono_mz"] > 50.0) & (
            (df["mono_mz"] - df["iso_mz"]).abs() <= np.minimum(MONO_MAX_DIFF_DA, 0.5 * df["iso_w"])
        )
        reverted = df["mono_valid"].astype(bool) & (~tight_valid)
        n_rev = int(reverted.sum())
        if n_rev > 0:
            df = df.copy()
            df.loc[reverted, "mono_valid"] = False
            df.loc[reverted, "prec_mz"] = df.loc[reverted, "iso_mz"]
        print(f"  Loaded cached {container_name} MS2 scans: {len(df):,} scans (mono_mz tightened: {n_rev} reverted)", flush=True)
        return df

    t0 = time.time()
    records = []
    n_files = len(qc_sub)
    for fi, (_, row) in enumerate(qc_sub.iterrows(), 1):
        fn = row["filename"]
        path = row["filepath"]
        delta_ppm = float(row["delta_ppm_file"])
        scale = 1.0 / (1.0 + delta_ppm * 1e-6)
        rep_tag = str(row["rep_tag"])
        nom_win = str(row["nom_win"])
        acq_date = str(row["acq_date"])

        raw = open_raw(path)
        try:
            hdr = raw.RunHeaderEx
            n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
            last_ms1_scan = -1
            last_ms1_mzs = np.empty(0, dtype=np.float64)
            last_ms1_ints = np.empty(0, dtype=np.float64)
            ms1_ring = {}  # tiny dict caching recent parent MS1 scans by scan number

            for s in range(n1, n2 + 1):
                ev = raw.GetScanEventStringForScanNumber(s)
                if " ms " in ev:
                    last_ms1_scan = s
                    continue
                if " ms2 " not in ev:
                    continue

                rt_min = float(raw.RetentionTimeFromScanNumber(s))
                if rt_min < 0.3 or rt_min > 30.8:
                    continue

                mzs_raw, ints_raw = get_centroid_arrays(raw, s)
                if len(mzs_raw) == 0:
                    continue
                bp = float(np.max(ints_raw))
                if bp < 500.0:
                    continue

                se = raw.GetScanEventForScanNumber(s)
                rx = se.GetReaction(0)
                iso_mz_raw = float(rx.PrecursorMass)
                iso_w = float(rx.IsolationWidth) if hasattr(rx, "IsolationWidth") else 1.0
                if iso_w <= 0.05 or iso_w > 20.0:
                    iso_w = 1.0
                iso_mz = iso_mz_raw * scale

                te = raw.GetTrailerExtraInformation(s)
                td = {k.strip(): v.strip() for k, v in zip(te.Labels, te.Values)}
                mono_raw = float(td.get("Monoisotopic M/Z:", "0") or 0.0)
                mono_mz = mono_raw * scale if mono_raw > 50.0 else 0.0
                # Trap defense #1: Monoisotopic M/Z must lie within +/- min(0.05 Da, 0.5*iso_w) of isolation center!
                mono_valid = (mono_mz > 50.0) and (abs(mono_mz - iso_mz) <= min(MONO_MAX_DIFF_DA, 0.5 * iso_w))
                prec_mz = mono_mz if mono_valid else iso_mz

                master_s = int(float(td.get("Master Scan Number:", "0") or 0))
                if master_s <= 0 or master_s < n1 or master_s > n2:
                    master_s = last_ms1_scan

                # Fetch & lock-mass-recalibrate parent MS1 scan (cached in small ring buffer)
                purity = np.nan
                ms1_int = 0.0
                if master_s > 0:
                    if master_s not in ms1_ring:
                        if len(ms1_ring) > 32:
                            ms1_ring.clear()
                        pm_raw, pi_raw = get_centroid_arrays(raw, master_s)
                        ms1_ring[master_s] = (pm_raw * scale, pi_raw)
                    pm, pi = ms1_ring[master_s]
                    if len(pm) > 0:
                        half_w = 0.5 * iso_w
                        lo_w = np.searchsorted(pm, iso_mz - half_w)
                        hi_w = np.searchsorted(pm, iso_mz + half_w)
                        if lo_w < hi_w:
                            win_m = pm[lo_w:hi_w]
                            win_i = pi[lo_w:hi_w]
                            tot_win = float(np.sum(win_i))
                            ptol = max(0.005, prec_mz * 10e-6)
                            near = np.abs(win_m - prec_mz) <= ptol
                            tgt_i = float(np.sum(win_i[near])) if np.any(near) else 0.0
                            ms1_int = float(np.max(win_i[near])) if np.any(near) else 0.0
                            if tot_win > 0:
                                purity = tgt_i / tot_win

                # Apply lock-mass recalibration to MS2 fragment ions & compact pre-filter
                mzs = mzs_raw * scale
                floor_i = max(200.0, 0.001 * bp)
                keep = (mzs >= 45.0) & (mzs <= prec_mz + 2.5) & (ints_raw >= floor_i)
                if not np.any(keep):
                    continue
                km = mzs[keep].astype(np.float64)
                ki = ints_raw[keep].astype(np.float32)

                records.append({
                    "source_file": fn,
                    "rep_tag": rep_tag,
                    "nom_win": nom_win,
                    "acq_date": acq_date,
                    "scan_num": s,
                    "rt_min": round(rt_min, 4),
                    "iso_mz": round(iso_mz, 5),
                    "iso_w": round(iso_w, 3),
                    "mono_mz": round(mono_mz, 5),
                    "mono_valid": bool(mono_valid),
                    "prec_mz": round(prec_mz, 5),
                    "ms1_int": float(ms1_int),
                    "purity": float(purity) if not np.isnan(purity) else np.nan,
                    "base_peak": float(np.max(ki)),
                    "tic": float(np.sum(ki)),
                    "delta_ppm_applied": delta_ppm,
                    "mzs": km.tolist(),
                    "ints": ki.tolist(),
                })
        finally:
            raw.Dispose()

        if fi % 10 == 0 or fi == n_files:
            print(f"    [{container_name:12s}] [{fi:2d}/{n_files}] ({time.time()-t0:5.1f}s) scans_acc={len(records):,}", flush=True)

    df = pd.DataFrame(records)
    df.to_parquet(cache_path, index=False)
    print(f"  Saved {container_name} scan cache: {len(df):,} MS2 scans ({time.time()-t0:.1f}s)", flush=True)
    return df


def build_consensus_orbitrap(scans, prec_mz, merge_tol_da=0.004, merge_tol_ppm=8.0,
                             dering_da=0.0205, min_rel_int=0.5):
    """
    Build Orbitrap consensus MS2 spectrum with:
      - Unified RF226 notch [226.50, 226.92] Da applied BEFORE base_peak/SNR/0.5% filtering
      - Strict fragment cap: 45.0 <= mz <= prec_mz + 2.0 Da
      - Orbitrap eFT <20.5 mDa side-lobe suppression preserving stronger peak's exact m/z
      - Strict v0.1.3/v0.2.0 mutually exclusive quality tiers: C_LowSignal / B2_LowFrag / B1_Chimeric / A_High
    """
    clean_scans = []
    n_rf_scans = 0
    for s in scans:
        mzs = np.asarray(s["mzs"], dtype=np.float64)
        ints = np.asarray(s["ints"], dtype=np.float64)
        mzs, ints, nb = filter_rf_spike(mzs, ints)
        if nb > 0:
            n_rf_scans += 1
        valid = (mzs >= 45.0) & (mzs <= prec_mz + 2.0) & (ints > 0)
        mzs, ints = mzs[valid], ints[valid]
        cs = dict(s)
        cs["mzs"] = mzs
        cs["ints"] = ints
        cs["tic"] = float(np.sum(ints)) if len(ints) else 0.0
        cs["base_peak"] = float(np.max(ints)) if len(ints) else 0.0
        clean_scans.append(cs)
    scans = clean_scans

    max_ms1 = max(float(s["ms1_int"]) for s in scans)
    max_tic = max(float(s["tic"]) for s in scans)
    max_bp = max(float(s["base_peak"]) for s in scans)

    # Cap consensus input to top 15 strongest apex scans to stay crisp & immune to chromatographic tail noise
    if max_ms1 >= 1e5:
        sel = [s for s in scans if s["ms1_int"] >= 0.25 * max_ms1 and s["base_peak"] >= 1000.0]
        if not sel:
            sel = [s for s in scans if s["ms1_int"] >= 0.10 * max_ms1 and s["base_peak"] >= 500.0]
    else:
        sel = []
    if not sel:
        sel = [s for s in scans if s["tic"] >= 0.30 * max_tic and s["base_peak"] >= 500.0]
    if not sel:
        sel = [max(scans, key=lambda x: (x["base_peak"], x["tic"]))]
    if len(sel) > 15:
        sel = sorted(sel, key=lambda x: (x["ms1_int"], x["base_peak"], x["tic"]), reverse=True)[:15]

    apex_scan = max(sel, key=lambda x: (x["ms1_int"], x["base_peak"], x["tic"]))
    ai = apex_scan["ints"]

    all_pts = []
    for si, s in enumerate(sel):
        mzs = s["mzs"]
        ints = s["ints"]
        if len(mzs) == 0:
            continue
        s_bp = float(np.max(ints))
        floor_i = max(300.0, 0.002 * s_bp)
        mask = (mzs >= 45.0) & (mzs <= prec_mz + 2.0) & (ints >= floor_i)
        for m, iv in zip(mzs[mask], ints[mask]):
            all_pts.append((float(m), float(iv), si))

    if not all_pts:
        return [], {
            "n_raw_scans": len(scans),
            "n_sel_scans": len(sel),
            "apex_rt_min": round(float(apex_scan["rt_min"]), 4),
            "max_ms1_int": round(float(max_ms1), 1),
            "max_ms2_bp": round(float(max_bp), 1),
            "precursor_purity": np.nan,
            "ms2_snr": 0.0,
            "n_fragments": 0,
            "n_non_prec_gt5pct": 0,
            "precursor_int_frac": 1.0,
            "low_frag_flag": True,
            "chimeric_flag": False,
            "fmd_noise_flag": False,
            "m59_dom_flag": False,
            "n_fmd_ge15": 0,
            "m59_tic_frac": 0.0,
            "quality_tier": "C_LowSignal",
            "n_dering_suppressed": 0,
            "n_rf226_removed_scans": n_rf_scans,
        }

    # Intensity-seeded peak merging across selected scans
    all_pts.sort(key=lambda x: x[1], reverse=True)
    clusters = []
    for m, iv, si in all_pts:
        tol = max(merge_tol_da, m * merge_tol_ppm * 1e-6)
        placed = False
        for c in clusters:
            cmz = c[0] / c[1]
            if abs(m - cmz) <= tol:
                c[0] += m * iv
                c[1] += iv
                c[2].add(si)
                placed = True
                break
        if not placed:
            clusters.append([m * iv, iv, {si}])

    n_sel = len(sel)
    max_c_int = max(c[1] for c in clusters)
    min_scans = max(2, math.ceil(0.35 * n_sel)) if n_sel >= 3 else 1

    kept = []
    for sum_wmz, sum_w, sset in clusters:
        cmz = sum_wmz / sum_w
        if cmz > prec_mz + 1.9999:
            continue
        rel = sum_w / max_c_int * 100.0
        if (len(sset) >= min_scans or rel >= 15.0) and rel >= min_rel_int:
            kept.append((cmz, sum_w, len(sset)))
    if not kept:
        kept = [
            (c[0] / c[1], c[1], len(c[2]))
            for c in clusters
            if (c[0] / c[1]) <= prec_mz + 2.0 and (c[1] / max_c_int * 100.0) >= min_rel_int
        ]

    # Orbitrap eFT side-lobe suppression (<20.5 mDa): preserve stronger peak's EXACT Orbitrap m/z!
    kept.sort(key=lambda x: x[1], reverse=True)
    deringed = []
    n_suppressed = 0
    for cmz, sw, scnt in kept:
        if any(abs(cmz - km) < dering_da for km, _, _ in deringed):
            n_suppressed += 1
            continue
        deringed.append((cmz, sw, scnt))

    deringed.sort(key=lambda x: x[0])
    max_k = max(k[1] for k in deringed) if deringed else 1.0
    cons_peaks = [(round(k[0], 5), round(k[1] / max_k * 100.0, 3)) for k in deringed]

    # Precursor + isotope region: [-0.5, +2.5] Da (prevents unfragmented M+1/M+2 from slipping into A_High)
    prec_frag_int = sum(p[1] for p in cons_peaks if (prec_mz - 0.5) <= p[0] <= (prec_mz + 2.5))
    tot_frag_int = sum(p[1] for p in cons_peaks)
    prec_frac = prec_frag_int / tot_frag_int if tot_frag_int > 0 else 1.0
    n_non_prec_gt5 = sum(
        1 for p in cons_peaks
        if not ((prec_mz - 0.5) <= p[0] <= (prec_mz + 2.5)) and p[1] >= 5.0
    )

    purities = [float(s["purity"]) for s in sel if s["purity"] is not None and not np.isnan(s["purity"])]
    med_purity = float(np.median(purities)) if purities else np.nan

    if len(ai) >= 10:
        noise_est = float(np.median(np.sort(ai)[:len(ai) // 2]))
        snr = float(np.max(ai) / max(noise_est, 500.0))
    elif len(ai) > 0:
        snr = float(np.max(ai) / 1000.0)
    else:
        snr = 0.0

    # Forbidden mass-defect noise gate (<300 Da, frac 0.35-0.85, >=15% rel int, >=3 peaks)
    n_fmd_ge15 = sum(
        1 for m, iv in cons_peaks
        if m < 300.0 and 0.35 <= (m - math.floor(m)) <= 0.85 and iv >= 15.0
    )
    fmd_noise = (n_fmd_ge15 >= 3)

    # Mobile-phase m/z 59.0609 ([ACN+NH4]+) dominance gate (>=50% TIC from 59.0609 with <2 other >=5% peaks)
    m59_int = sum(iv for m, iv in cons_peaks if M59_LO <= m <= M59_HI)
    m59_frac = m59_int / tot_frag_int if tot_frag_int > 0 else 0.0
    n_non59_gt5 = sum(1 for m, iv in cons_peaks if not (M59_LO <= m <= M59_HI) and iv >= 5.0)
    m59_dom = (m59_frac >= 0.50) and (n_non59_gt5 < 2)

    low_sig = (max_bp < 5000.0) or (snr < 5.0) or (len(cons_peaks) == 0) or fmd_noise
    chimeric = np.isnan(med_purity) or (med_purity < 0.70)
    low_frag = ((prec_frac >= 0.80) and (n_non_prec_gt5 <= 1)) or (len(cons_peaks) < 2) or m59_dom

    if low_sig:
        tier = "C_LowSignal"
    elif low_frag:
        tier = "B2_LowFrag"
    elif chimeric:
        tier = "B1_Chimeric"
    else:
        tier = "A_High"

    meta = {
        "n_raw_scans": len(scans),
        "n_sel_scans": n_sel,
        "apex_rt_min": round(float(apex_scan["rt_min"]), 4),
        "max_ms1_int": round(float(max_ms1), 1),
        "max_ms2_bp": round(float(max_bp), 1),
        "precursor_purity": round(med_purity, 3) if not np.isnan(med_purity) else np.nan,
        "ms2_snr": round(snr, 2),
        "n_fragments": len(cons_peaks),
        "n_non_prec_gt5pct": n_non_prec_gt5,
        "precursor_int_frac": round(prec_frac, 3),
        "low_frag_flag": bool(low_frag),
        "chimeric_flag": bool(chimeric),
        "fmd_noise_flag": bool(fmd_noise),
        "m59_dom_flag": bool(m59_dom),
        "n_fmd_ge15": int(n_fmd_ge15),
        "m59_tic_frac": round(float(m59_frac), 3),
        "quality_tier": tier,
        "n_dering_suppressed": n_suppressed,
        "n_rf226_removed_scans": n_rf_scans,
    }
    return cons_peaks, meta


def cluster_and_build_dda_library(scan_df, container_name, prefix, ms1_df=None, mz_tol_ppm=8.0, rt_tol_min=0.25):
    """Intensity-seeded greedy clustering of lock-mass-recalibrated DDA MS2 scans into consensus features."""
    t0 = time.time()
    n = len(scan_df)
    if n == 0:
        return pd.DataFrame()

    # Sort descending by (ms1_int, base_peak, tic) so strongest apex scan seeds every cluster
    sdf = scan_df.sort_values(["ms1_int", "base_peak", "tic"], ascending=False).reset_index(drop=True)
    pmzs = sdf["prec_mz"].values
    rts = sdf["rt_min"].values
    order = np.argsort(pmzs)
    spmzs = pmzs[order]
    used = np.zeros(n, dtype=bool)

    clusters_idx = []
    for i in range(n):
        if used[i]:
            continue
        m0, r0 = pmzs[i], rts[i]
        tol = max(0.004, m0 * mz_tol_ppm * 1e-6)
        lo = np.searchsorted(spmzs, m0 - tol, side="left")
        hi = np.searchsorted(spmzs, m0 + tol, side="right")
        members = [i]
        used[i] = True
        for k in range(lo, hi):
            j = order[k]
            if not used[j] and abs(rts[j] - r0) <= rt_tol_min:
                used[j] = True
                members.append(j)
        clusters_idx.append(members)

    print(f"  [{container_name}] Clustered {n:,} MS2 scans -> {len(clusters_idx):,} unique precursor clusters ({time.time()-t0:.1f}s)", flush=True)

    # Pre-index aligned MS1 table for linkage
    has_ms1 = ms1_df is not None and len(ms1_df) > 0
    if has_ms1:
        m1_mz = ms1_df["mz"].values
        m1_rt = ms1_df["rt_min"].values
        m1_h = ms1_df["max_height"].values
        m1_fid = ms1_df["feature_id"].values
        m1_iso = ms1_df["is_c13_isotope"].values
        m1_fc = ms1_df["fc_vs_blank_chevid"].values if "fc_vs_blank_chevid" in ms1_df.columns else np.full(len(ms1_df), np.nan)
        m1_bdet = ms1_df["detected_in_blank_chevid"].values if "detected_in_blank_chevid" in ms1_df.columns else np.zeros(len(ms1_df), dtype=bool)
        m1_bdom = ms1_df["blank_dominated_flag"].values if "blank_dominated_flag" in ms1_df.columns else np.zeros(len(ms1_df), dtype=bool)
        m1_ord = np.argsort(m1_mz)
        m1_smz = m1_mz[m1_ord]

    # Convert needed columns once for fast indexing
    recs = sdf.to_dict("records")
    out_rows = []
    for ci, idxs in enumerate(clusters_idx):
        c_scans = [recs[j] for j in idxs]
        ws = np.array([max(float(s["ms1_int"]), float(s["base_peak"]), 1.0) for s in c_scans], dtype=np.float64)
        obs_pmz = round(float(np.average([float(s["prec_mz"]) for s in c_scans], weights=ws)), 5)
        n_mono_g = sum(1 for s in c_scans if (float(s["mono_mz"]) > 50.0 and not bool(s["mono_valid"])))
        rounds = sorted(set(str(s["rep_tag"]) for s in c_scans))
        wins = sorted(set(str(s["nom_win"]) for s in c_scans))
        has_r02_excl = ("R02-Excl" in rounds)
        only_r02_excl = (rounds == ["R02-Excl"])

        cons, meta = build_consensus_orbitrap(c_scans, obs_pmz)
        if len(cons) == 0:
            # Pure RF226-only scan cluster with zero real fragment ions after notching -> drop cleanly
            continue
        apex_rt = float(meta["apex_rt_min"])

        # Link to aligned MS1
        ms1_fid, ms1_h, ms1_iso, ms1_fc, ms1_bdet, ms1_bdom = "", np.nan, False, np.nan, False, False
        if has_ms1:
            tol = max(0.005, obs_pmz * 10e-6)
            lo = np.searchsorted(m1_smz, obs_pmz - tol, side="left")
            hi = np.searchsorted(m1_smz, obs_pmz + tol, side="right")
            best_j, best_h = -1, -1.0
            for k in range(lo, hi):
                j = m1_ord[k]
                if abs(m1_rt[j] - apex_rt) <= 0.28 and m1_h[j] > best_h:
                    best_h = m1_h[j]
                    best_j = j
            if best_j >= 0:
                ms1_fid = str(m1_fid[best_j])
                ms1_h = round(float(m1_h[best_j]), 1)
                ms1_iso = bool(m1_iso[best_j])
                ms1_fc = float(m1_fc[best_j]) if not pd.isna(m1_fc[best_j]) else np.nan
                ms1_bdet = bool(m1_bdet[best_j])
                ms1_bdom = bool(m1_bdom[best_j])

        out_rows.append({
            "container": container_name,
            "polarity": "Pos",
            "precursor_mz": round(obs_pmz, 5),
            "rt_min": apex_rt,
            "ce": "sHCD30-35-40-45-50 (stepped 5-step HCD)",
            "n_rounds": len(rounds),
            "rounds_seen": ",".join(rounds),
            "has_r02_excl": has_r02_excl,
            "only_r02_excl": only_r02_excl,
            "windows_seen": ",".join(wins),
            "n_mono_mz_guarded": n_mono_g,
            "ms1_feature_id": ms1_fid,
            "ms1_aligned_height": ms1_h,
            "is_c13_isotope_ms1": ms1_iso,
            "fc_vs_blank_chevid": ms1_fc,
            "detected_in_blank_ms1": ms1_bdet,
            "blank_dominated_ms1_flag": ms1_bdom,
            **meta,
            "consensus_ms2": json.dumps(cons),
        })

    df = pd.DataFrame(out_rows).sort_values(["precursor_mz", "rt_min"]).reset_index(drop=True)
    df.insert(0, "ms2_id", [f"{prefix}{i+1:05d}" for i in range(len(df))])
    return df


def cosine_noprec(p1, p2, prec_mz, min_mz=85.0, tol_da=0.015):
    """Modified dot-product cosine excluding precursor region [prec_mz-1.5, prec_mz+2.5] and <min_mz."""
    f1 = [(m, i) for m, i in p1 if m >= min_mz and not (prec_mz - 1.5 <= m <= prec_mz + 2.5)]
    f2 = [(m, i) for m, i in p2 if m >= min_mz and not (prec_mz - 1.5 <= m <= prec_mz + 2.5)]
    if not f1 or not f2:
        return np.nan, 0
    v1 = np.array([x[1] for x in f1], dtype=np.float64)
    v2 = np.array([x[1] for x in f2], dtype=np.float64)
    n1 = float(np.linalg.norm(v1))
    n2 = float(np.linalg.norm(v2))
    if n1 <= 0 or n2 <= 0:
        return np.nan, 0
    used2 = set()
    dot = 0.0
    nmatch = 0
    for m1, i1 in sorted(f1, key=lambda x: x[1], reverse=True):
        best_j = -1
        best_i2 = -1.0
        for j, (m2, i2) in enumerate(f2):
            if j in used2:
                continue
            if abs(m1 - m2) <= tol_da and i2 > best_i2:
                best_i2 = i2
                best_j = j
        if best_j >= 0:
            used2.add(best_j)
            dot += i1 * best_i2
            nmatch += 1
    return round(dot / (n1 * n2), 4), nmatch


def attach_blank_ms2_flags(sample_df, blank_ms2_df, mz_tol_ppm=10.0, rt_tol_min=0.30):
    """Cross-check sample MS2 features against Blank-CheviD MS2 library to flag blank-dominated features."""
    d = sample_df.reset_index(drop=True).copy()
    bmz = blank_ms2_df["precursor_mz"].values
    brt = blank_ms2_df["rt_min"].values
    bbp = blank_ms2_df["max_ms2_bp"].values
    bid = blank_ms2_df["ms2_id"].values
    bpks = [json.loads(s) for s in blank_ms2_df["consensus_ms2"].values]
    bord = np.argsort(bmz)
    sbmz = bmz[bord]

    in_b = np.zeros(len(d), dtype=bool)
    b_mid = [""] * len(d)
    b_bp = np.zeros(len(d), dtype=np.float64)
    b_cos = np.full(len(d), np.nan, dtype=np.float64)

    for i, r in d.iterrows():
        pm = float(r["precursor_mz"])
        rt = float(r["rt_min"])
        tol = max(0.006, pm * mz_tol_ppm * 1e-6)
        lo = np.searchsorted(sbmz, pm - tol, side="left")
        hi = np.searchsorted(sbmz, pm + tol, side="right")
        best_j, best_val = -1, -1.0
        for k in range(lo, hi):
            j = bord[k]
            if abs(brt[j] - rt) <= rt_tol_min and bbp[j] > best_val:
                best_val = bbp[j]
                best_j = j
        if best_j >= 0:
            in_b[i] = True
            b_mid[i] = str(bid[best_j])
            b_bp[i] = float(bbp[best_j])
            cos, _ = cosine_noprec(json.loads(r["consensus_ms2"]), bpks[best_j], pm)
            b_cos[i] = cos

    d["in_blank_chevid_ms2"] = in_b
    d["blank_chevid_ms2_id"] = b_mid
    d["blank_chevid_ms2_bp"] = np.round(b_bp, 1)
    d["blank_chevid_ms2_cos"] = b_cos
    # Flag blank-dominated if MS1 blank_dominated_flag (FC<2) OR (unlinked to MS1 & Blank MS2 >= 0.5x sample MS2 BP)
    d["blank_dominated_flag"] = (
        d["blank_dominated_ms1_flag"]
        | (
            d["in_blank_chevid_ms2"]
            & (d["blank_chevid_ms2_bp"] >= 0.5 * d["max_ms2_bp"])
            & (d["fc_vs_blank_chevid"].isna() | (d["fc_vs_blank_chevid"] < 2.0))
        )
    )
    return d


def export_and_audit_library(df, base_name):
    pq_path = os.path.join(OUT_DIR, f"{base_name}.parquet")
    csv_path = os.path.join(OUT_DIR, f"{base_name}.csv")
    msp_path = os.path.join(OUT_DIR, f"{base_name}.msp")

    df.to_parquet(pq_path, index=False)
    df.to_csv(csv_path, index=False)

    n_msp = 0
    with open(msp_path, "w", encoding="utf-8") as f:
        for _, r in df.iterrows():
            peaks = json.loads(r["consensus_ms2"])
            if not peaks:
                continue
            n_msp += 1
            pmz = float(r["precursor_mz"])
            rt = float(r["rt_min"])
            fc_s = f"{r['fc_vs_blank_chevid']:.2f}" if pd.notna(r["fc_vs_blank_chevid"]) else "NA"
            f.write(f"NAME: {r['ms2_id']}_{r['container']}_mz{pmz:.4f}_RT{rt:.2f}\n")
            f.write(f"PRECURSORMZ: {pmz:.5f}\n")
            f.write(f"RETENTIONTIME: {rt:.4f}\n")
            f.write("IONMODE: Positive\n")
            f.write("INSTRUMENTTYPE: Orbitrap\n")
            f.write("INSTRUMENT: Thermo Exploris 240\n")
            f.write("COLLISIONENERGY: stepped HCD 30-35-40-45-50\n")
            f.write(
                f"COMMENT: container={r['container']};tier={r['quality_tier']};"
                f"purity={r['precursor_purity']};low_frag={r['low_frag_flag']};"
                f"chimeric={r['chimeric_flag']};n_scans={r['n_raw_scans']};"
                f"n_rounds={r['n_rounds']};fc_blank={fc_s};"
                f"blank_dom={r['blank_dominated_flag']};c13_iso={r['is_c13_isotope_ms1']}\n"
            )
            f.write(f"Num Peaks: {len(peaks)}\n")
            for m, iv in peaks:
                f.write(f"{m:.5f} {iv:.3f}\n")
            f.write("\n")

    # Strict zero-artifact self-audit on BOTH parquet AND parsed MSP!
    pq_split20 = pq_above2 = pq_rf226 = pq_ahigh_bad = 0
    for _, r in df.iterrows():
        pks = json.loads(r["consensus_ms2"])
        pmz = float(r["precursor_mz"])
        mzs = sorted(p[0] for p in pks)
        if any(m > pmz + 2.0001 for m in mzs):
            pq_above2 += 1
        if any((mzs[k + 1] - mzs[k]) < 0.0199 for k in range(len(mzs) - 1)):
            pq_split20 += 1
        if any(RF_SPIKE_LO <= m <= RF_SPIKE_HI for m in mzs):
            pq_rf226 += 1
        if r["quality_tier"] == "A_High":
            if (
                pd.isna(r["precursor_purity"])
                or float(r["precursor_purity"]) < 0.70
                or bool(r["low_frag_flag"])
                or bool(r.get("fmd_noise_flag", False))
                or bool(r.get("m59_dom_flag", False))
                or float(r["max_ms2_bp"]) < 5000.0
                or float(r["ms2_snr"]) < 5.0
                or len(pks) < 2
            ):
                pq_ahigh_bad += 1

    # Parse exported MSP directly to confirm 100% parity
    msp_entries = 0
    msp_split20 = msp_above2 = msp_rf226 = msp_num_bad = 0
    cur_pmz = None
    cur_np = None
    cur_mzs = []
    with open(msp_path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                if cur_pmz is not None:
                    msp_entries += 1
                    if len(cur_mzs) != cur_np:
                        msp_num_bad += 1
                    cur_mzs.sort()
                    if any(m > cur_pmz + 2.0001 for m in cur_mzs):
                        msp_above2 += 1
                    if any((cur_mzs[k + 1] - cur_mzs[k]) < 0.0199 for k in range(len(cur_mzs) - 1)):
                        msp_split20 += 1
                    if any(RF_SPIKE_LO <= m <= RF_SPIKE_HI for m in cur_mzs):
                        msp_rf226 += 1
                    cur_pmz = None
                    cur_np = None
                    cur_mzs = []
                continue
            if s.startswith("PRECURSORMZ:"):
                cur_pmz = float(s.split(":", 1)[1].strip())
            elif s.startswith("Num Peaks:"):
                cur_np = int(s.split(":", 1)[1].strip())
            elif s[0].isdigit():
                cur_mzs.append(float(s.split()[0]))

    tcounts = df["quality_tier"].value_counts().to_dict()
    full_tiers = {k: int(tcounts.get(k, 0)) for k in ["A_High", "B1_Chimeric", "B2_LowFrag", "C_LowSignal"]}
    return {
        "n_features": int(len(df)),
        "n_msp_entries": int(msp_entries),
        "msp_parity_ok": (msp_entries == int((df["n_fragments"] > 0).sum())),
        "tier_counts": full_tiers,
        "tier_sum_ok": (sum(full_tiers.values()) == len(df)),
        "n_ahigh_non_blank_dom": int(((df["quality_tier"] == "A_High") & (~df["blank_dominated_flag"])).sum()),
        "n_ahigh_non_blank_non_c13": int(((df["quality_tier"] == "A_High") & (~df["blank_dominated_flag"]) & (~df["is_c13_isotope_ms1"])).sum()),
        "n_blank_dominated": int(df["blank_dominated_flag"].sum()),
        "n_in_blank_ms2": int(df["in_blank_chevid_ms2"].sum()),
        "n_c13_isotope_ms1": int(df["is_c13_isotope_ms1"].sum()),
        "n_has_r02_excl": int(df["has_r02_excl"].sum()),
        "n_only_r02_excl": int(df["only_r02_excl"].sum()),
        "n_mono_mz_guarded_scans": int(df["n_mono_mz_guarded"].sum()),
        "n_dering_suppressed_peaks": int(df["n_dering_suppressed"].sum()),
        "n_rf226_removed_scans": int(df["n_rf226_removed_scans"].sum()),
        "median_purity": round(float(df["precursor_purity"].dropna().median()), 3) if df["precursor_purity"].notna().any() else np.nan,
        "median_n_fragments": int(df["n_fragments"].median()) if len(df) else 0,
        "audit": {
            "pq_split20": pq_split20, "pq_above2": pq_above2, "pq_rf226": pq_rf226, "pq_ahigh_bad": pq_ahigh_bad,
            "msp_split20": msp_split20, "msp_above2": msp_above2, "msp_rf226": msp_rf226, "msp_num_bad": msp_num_bad,
            "all_zero": (pq_split20 + pq_above2 + pq_rf226 + pq_ahigh_bad + msp_split20 + msp_above2 + msp_rf226 + msp_num_bad == 0),
        },
    }


def main():
    t0 = time.time()
    qc = pd.read_csv(QC_PATH)
    m2_qc = qc[qc["mode"] == "MS2"].reset_index(drop=True)
    print(f"Step 3: Extracting lock-mass-recalibrated MS2 consensus libraries across ALL {len(m2_qc)} MS2 .raw files...", flush=True)

    blank_ms1 = pd.read_parquet(os.path.join(STEP2_DIR, "exploris2026_blank_chevid_pos_aligned_ms1.parquet"))
    fisher_ms1 = pd.read_parquet(os.path.join(STEP2_DIR, "exploris2026_fisher_pos_aligned_ms1.parquet"))
    axygen_ms1 = pd.read_parquet(os.path.join(STEP2_DIR, "exploris2026_axygen_pos_aligned_ms1.parquet"))

    # 1. Blank-CheviD (13 MS2 files)
    blk_scans = extract_ms2_scans_for_container(m2_qc[m2_qc["container"] == "Blank-CheviD"], "Blank-CheviD")
    blk_lib = cluster_and_build_dda_library(blk_scans, "Blank-CheviD", "EX26_BLK_MS2_", ms1_df=blank_ms1)
    blk_lib["in_blank_chevid_ms2"] = True
    blk_lib["blank_chevid_ms2_id"] = blk_lib["ms2_id"]
    blk_lib["blank_chevid_ms2_bp"] = blk_lib["max_ms2_bp"]
    blk_lib["blank_chevid_ms2_cos"] = 1.0
    blk_lib["blank_dominated_flag"] = True

    # 2. Fisher (91 MS2 files — ALL 7 rounds including healthy R02-Excl!)
    fsh_scans = extract_ms2_scans_for_container(m2_qc[m2_qc["container"] == "Fisher"], "Fisher")
    fsh_lib = cluster_and_build_dda_library(fsh_scans, "Fisher", "EX26_FSH_MS2_", ms1_df=fisher_ms1)
    fsh_lib = attach_blank_ms2_flags(fsh_lib, blk_lib)

    # 3. Axygen (39 MS2 files — ALL 3 rounds!)
    axy_scans = extract_ms2_scans_for_container(m2_qc[m2_qc["container"] == "Axygen"], "Axygen")
    axy_lib = cluster_and_build_dda_library(axy_scans, "Axygen", "EX26_AXY_MS2_", ms1_df=axygen_ms1)
    axy_lib = attach_blank_ms2_flags(axy_lib, blk_lib)

    summary = {"runtime_sec": 0.0, "n_ms2_files_total": int(len(m2_qc))}
    for base, df in [
        ("exploris2026_fisher_pos_ms2_library", fsh_lib),
        ("exploris2026_axygen_pos_ms2_library", axy_lib),
        ("exploris2026_blank_chevid_pos_ms2_library", blk_lib),
    ]:
        st = export_and_audit_library(df, base)
        summary[base] = st
        print(f"\n=== {base} ===", flush=True)
        print(f"  n={st['n_features']} | msp={st['n_msp_entries']} (parity={st['msp_parity_ok']}) | tiers={st['tier_counts']}", flush=True)
        print(f"  A_High non-blank={st['n_ahigh_non_blank_dom']} (mono={st['n_ahigh_non_blank_non_c13']}) | blank_dom={st['n_blank_dominated']} | R02-Excl unique={st['n_only_r02_excl']}", flush=True)
        print(f"  AUDIT: {st['audit']}", flush=True)

    summary["runtime_sec"] = round(time.time() - t0, 1)
    with open(os.path.join(OUT_DIR, "step3_ms2_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n=== STEP 3 COMPLETE ({summary['runtime_sec']}s) ===", flush=True)


if __name__ == "__main__":
    main()
