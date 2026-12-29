"""
Thermo Exploris 240 (Nov 2024 Eppendorf) Targeted sHCD 30-40-50 eV Consensus MS2 Library Builder.

FROZEN SCAN-CACHE CONTRACT:
  This script builds the targeted MS2 consensus libraries directly from the frozen Nov 2024
  raw-scan cache under `step3_ms2/scan_cache/`:
    - `Pos_E27_raw_scans.parquet` (15,450 scans across 35 Pos E27 .raw files)
    - `Pos_E30_raw_scans.parquet` (15,047 scans across 35 Pos E30 .raw files)
    - `Neg_E27_raw_scans.parquet` ( 7,953 scans across 20 Neg E27 .raw files)
  Required 16 columns:
    source_file, scan_num, rt_min, iso_mz, mono_mz, mono_valid, prec_mz, iso_width,
    charge, hcd_energy, ms1_int, purity, tic, base_peak, mzs, ints
  Note: The legacy one-off raw-to-parquet scan extractor was retired during the DDA->Targeted
  refactor; for new 2026 Exploris raw extraction see `step3_exploris2026_ms2_libraries.py`.
  All v0.1.3 artifact guards (tight <=0.05 Da Monoisotopic M/Z guard, widened [226.68, 226.92]
  RF226 notch, 1-peak A_High closure, and sched_rt_missed_apex demotion) are applied cleanly
  downstream of the frozen scan cache without re-reading the 90 .raw files.
"""
import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import re
import glob
import math
import time
import json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from thermo_exploris_raw_helper import open_raw, get_centroid_arrays

RAW_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Thermo_Exploris240")
STEP2_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris/step2_ms1")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris/step3_ms2")
CACHE_DIR = os.path.join(OUT_DIR, "scan_cache")
os.makedirs(CACHE_DIR, exist_ok=True)


def normalize_cid(raw_name):
    s = str(raw_name).strip()
    if re.fullmatch(r"\d+", s):
        return f"P{int(s):04d}"
    m = re.fullmatch(r"P(\d+)", s, re.I)
    if m:
        return f"P{int(m.group(1)):04d}"
    return s


def parse_inclusion_list_from_raw(raw_path):
    """Extract embedded Thermo TargetedInclusionMassList from InstrumentMethod(1)."""
    bn = os.path.basename(raw_path)
    raw = open_raw(raw_path)
    targets = []
    try:
        nm = int(raw.InstrumentMethodsCount)
        txt = ""
        for mi in range(nm):
            t = raw.GetInstrumentMethod(mi)
            if "Mass List Table" in t:
                txt = t
                break
        if not txt:
            return targets

        # Extract MS1 scan range from method or first MS1 scan
        ms1_lo, ms1_hi = np.nan, np.nan
        n1, n2 = int(raw.RunHeaderEx.FirstSpectrum), int(raw.RunHeaderEx.LastSpectrum)
        for s in range(n1, min(n1 + 20, n2 + 1)):
            ev = raw.GetScanEventStringForScanNumber(s)
            if " ms " in ev:
                mr = re.search(r"\[(\d+\.\d+)-(\d+\.\d+)\]", ev)
                if mr:
                    ms1_lo, ms1_hi = float(mr.group(1)), float(mr.group(2))
                break

        in_table = False
        header_seen = False
        for line in txt.splitlines():
            if ">>>>>>>>>>>>> Mass List Table <<<<<<<<<<<<<<" in line:
                in_table = True
                header_seen = False
                continue
            if ">>>>>>>>>>>>> End Mass List Table <<<<<<<<<<<<<<" in line:
                in_table = False
                continue
            if not in_table:
                continue
            parts = [p.strip() for p in line.split("|") if p.strip() != ""]
            if not parts:
                continue
            if not header_seen:
                header_seen = True
                continue
            if len(parts) >= 4:
                try:
                    cname = parts[0]
                    tmz = float(parts[1])
                    trt = float(parts[2])
                    twin = float(parts[3])
                    hcd = parts[4] if len(parts) >= 5 else "30,40,50"
                    targets.append({
                        "source_file": bn,
                        "raw_compound_name": cname,
                        "contaminant_id": normalize_cid(cname),
                        "target_mz": tmz,
                        "sched_rt_min": trt,
                        "sched_window_min": twin,
                        "sched_hcd_v": hcd,
                        "file_ms1_lo": ms1_lo,
                        "file_ms1_hi": ms1_hi,
                        "outside_ms1_scan_range": bool(
                            (not np.isnan(ms1_lo)) and (tmz < ms1_lo or tmz > ms1_hi)
                        ),
                    })
                except ValueError:
                    pass
    finally:
        raw.Dispose()
    return targets


RF_SPIKE_LO = 226.68
RF_SPIKE_HI = 226.92
MONO_GUARD_DA = 0.05


def filter_rf_spike(mzs, ints):
    """Remove persistent Exploris 240 electronic RF interference spike & eFT sidebands [226.68, 226.92] Da."""
    if len(mzs) == 0:
        return mzs, ints, 0
    bad = (mzs >= RF_SPIKE_LO) & (mzs <= RF_SPIKE_HI)
    n_bad = int(np.sum(bad))
    if n_bad == 0:
        return mzs, ints, 0
    return mzs[~bad], ints[~bad], n_bad


def build_consensus_orbitrap(scans, prec_mz, merge_tol_da=0.005, merge_tol_ppm=10.0,
                             dering_da=0.020, min_rel_int=0.5):
    """Build consensus Orbitrap MS2 spectrum with RF-spike notch [226.75-226.84], eFT <20 mDa de-ringing & <=prec+2.0 cap."""
    if not scans:
        return [], {
            "n_raw_scans": 0,
            "n_sel_scans": 0,
            "apex_rt_min": np.nan,
            "max_ms1_int": 0.0,
            "max_ms2_bp": 0.0,
            "precursor_purity": np.nan,
            "ms2_snr": 0.0,
            "n_fragments": 0,
            "n_non_prec_gt5pct": 0,
            "precursor_int_frac": np.nan,
            "low_frag_flag": False,
            "chimeric_flag": False,
            "quality_tier": "D_NoMS2",
            "n_dering_suppressed": 0,
            "n_rf226_removed_scans": 0,
        }, []

    # Clean each scan of the persistent Exploris 240 RF spike at 226.795 +/- 0.045 Da BEFORE scan selection/QC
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

    apex_scan = max(sel, key=lambda x: (x["ms1_int"], x["tic"], x["base_peak"]))
    am = np.asarray(apex_scan["mzs"], dtype=np.float64)
    ai = np.asarray(apex_scan["ints"], dtype=np.float64)
    amask = (am >= 45.0) & (am <= prec_mz + 2.0) & (ai > 0)
    am, ai = am[amask], ai[amask]
    if len(ai) > 0:
        abp = float(np.max(ai))
        apex_peaks = [(round(float(m), 5), round(float(i / abp * 100.0), 3))
                      for m, i in zip(am, ai) if (i / abp * 100.0) >= min_rel_int]
    else:
        apex_peaks = []

    all_pts = []
    for si, s in enumerate(sel):
        mzs = np.asarray(s["mzs"], dtype=np.float64)
        ints = np.asarray(s["ints"], dtype=np.float64)
        if len(mzs) == 0:
            continue
        s_bp = float(np.max(ints))
        floor_i = max(300.0, 0.002 * s_bp)
        mask = (mzs >= 45.0) & (mzs <= prec_mz + 2.0) & (ints >= floor_i)
        for m, i in zip(mzs[mask], ints[mask]):
            all_pts.append((float(m), float(i), si))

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
            "quality_tier": "C_LowSignal",
            "n_dering_suppressed": 0,
            "n_rf226_removed_scans": n_rf_scans,
        }, apex_peaks

    all_pts.sort(key=lambda x: x[1], reverse=True)
    clusters = []
    for m, i, si in all_pts:
        tol = max(merge_tol_da, m * merge_tol_ppm * 1e-6)
        placed = False
        for c in clusters:
            cmz = c[0] / c[1]
            if abs(m - cmz) <= tol:
                c[0] += m * i
                c[1] += i
                c[2].add(si)
                if i > c[3]:
                    c[3] = i
                placed = True
                break
        if not placed:
            clusters.append([m * i, i, {si}, i])

    n_sel = len(sel)
    max_c_int = max(c[1] for c in clusters)
    min_scans = max(2, math.ceil(0.35 * n_sel)) if n_sel >= 3 else 1

    kept = []
    for sum_wmz, sum_w, sset, max_si in clusters:
        cmz = sum_wmz / sum_w
        if cmz > prec_mz + 2.0:
            continue
        rel = sum_w / max_c_int * 100.0
        if (len(sset) >= min_scans or rel >= 15.0) and rel >= min_rel_int:
            kept.append((cmz, sum_w, len(sset)))
    if not kept:
        kept = [(c[0] / c[1], c[1], len(c[2])) for c in clusters
                if (c[0] / c[1]) <= prec_mz + 2.0 and (c[1] / max_c_int * 100.0) >= min_rel_int]

    # Orbitrap eFT side-lobe / <20 mDa split-peak suppression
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

    # Precursor + isotope region: [-0.5, +2.5] Da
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
    else:
        snr = float(max_bp / 1000.0)

    low_sig = (max_bp < 5000.0) or (snr < 3.0) or (len(cons_peaks) == 0)
    chimeric = (not np.isnan(med_purity)) and (med_purity < 0.70)
    # Close 1-peak A_High loophole: require >=2 peaks in addition to non-precursor fragmentation check
    low_frag = ((prec_frac > 0.85) and (n_non_prec_gt5 <= 1)) or (len(cons_peaks) < 2)

    if low_sig:
        tier = "C_LowSignal"
    elif chimeric:
        tier = "B1_Chimeric"
    elif low_frag:
        tier = "B2_LowFrag"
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
        "quality_tier": tier,
        "n_dering_suppressed": n_suppressed,
        "n_rf226_removed_scans": n_rf_scans,
    }
    return cons_peaks, meta, apex_peaks


def build_targeted_library(inc_df, scan_records, pol, batch_label, ms1_df=None):
    # Index scans by source_file
    scans_by_file = {}
    for s in scan_records:
        scans_by_file.setdefault(s["source_file"], []).append(s)

    # Pre-index MS1 table (aligned Res120K)
    if ms1_df is not None and len(ms1_df) > 0:
        m1_mz = ms1_df["mz"].values
        m1_rt = ms1_df["rt_min"].values
        m1_h = ms1_df["max_height"].values
        m1_fid = ms1_df["feature_id"].values
        m1_ord = np.argsort(m1_mz)
        m1_smz = m1_mz[m1_ord]
    else:
        m1_mz = None

    rows = []
    unassigned_scans = 0
    # Match scans in each file to that file's inclusion targets
    for src_file, grp_t in inc_df.groupby("source_file", sort=True):
        f_scans = scans_by_file.get(src_file, [])
        t_list = grp_t.reset_index(drop=True)
        buckets = {ti: [] for ti in range(len(t_list))}

        for sc in f_scans:
            imz = float(sc["iso_mz"])
            rt = float(sc["rt_min"])
            best_ti = None
            best_score = 1e9
            for ti, tr in t_list.iterrows():
                tmz = float(tr["target_mz"])
                trt = float(tr["sched_rt_min"])
                half_w = 0.5 * float(tr["sched_window_min"])
                # Method uses +/-10 ppm on target_mz (allow +/-25 ppm or 0.025 Da to be safe for drift)
                dmz_tol = max(0.025, tmz * 25e-6)
                if abs(imz - tmz) <= dmz_tol and abs(rt - trt) <= (half_w + 0.20):
                    score = abs(imz - tmz) / max(tmz, 1.0) * 1e6 + 5.0 * abs(rt - trt)
                    if score < best_score:
                        best_score = score
                        best_ti = ti
            if best_ti is not None:
                buckets[best_ti].append(sc)
            else:
                unassigned_scans += 1

        for ti, tr in t_list.iterrows():
            b_scans = buckets[ti]
            tmz = float(tr["target_mz"])
            trt = float(tr["sched_rt_min"])
            twin = float(tr["sched_window_min"])

            if b_scans:
                # Re-guard cached Thermo Monoisotopic M/Z tightly to <= min(0.05 Da, 0.5*iso_w)
                # so false multi-charge jumps (-0.328 Da z=3 / -0.500 Da z=2) never corrupt precursor_mz or purity!
                guarded_scans = []
                eff_pmzs = []
                n_mono_g = 0
                for s in b_scans:
                    iso_mz_s = float(s["iso_mz"])
                    mono_mz_s = float(s["mono_mz"])
                    iso_w_s = float(s.get("iso_width", 1.0) or 1.0)
                    mono_tol = min(MONO_GUARD_DA, 0.5 * iso_w_s)
                    tight_ok = (mono_mz_s > 50.0) and (abs(mono_mz_s - iso_mz_s) <= mono_tol)
                    bad_mono = (mono_mz_s > 50.0) and (not tight_ok)
                    if bad_mono:
                        n_mono_g += 1
                    old_accepted_bad = bool(s.get("mono_valid", False)) and (not tight_ok)
                    if tight_ok:
                        eff_pmzs.append(float(s["prec_mz"]))
                        guarded_scans.append(s)
                    elif old_accepted_bad:
                        eff_pmzs.append(iso_mz_s)
                        cs = dict(s)
                        cs["prec_mz"] = iso_mz_s
                        # Cached purity was evaluated around shifted false mono_mz -> exclude from median purity
                        cs["purity"] = np.nan
                        guarded_scans.append(cs)
                    else:
                        eff_pmzs.append(float(s["prec_mz"]))
                        guarded_scans.append(s)
                ws = np.array([max(float(s["ms1_int"]), float(s["tic"]), 1.0) for s in guarded_scans], dtype=np.float64)
                obs_pmz = float(np.average(eff_pmzs, weights=ws))
            else:
                guarded_scans = []
                obs_pmz = tmz
                n_mono_g = 0

            cons, meta, apex = build_consensus_orbitrap(guarded_scans, obs_pmz)

            # Link to aligned MS1: (1) inside scheduled window, AND (2) global strongest MS1 peak at exact m/z
            win_fid, win_mz, win_rt, win_h = None, np.nan, np.nan, np.nan
            glob_fid, glob_mz, glob_rt, glob_h = None, np.nan, np.nan, np.nan
            if m1_mz is not None:
                tol = max(0.008, tmz * 15e-6)
                lo = np.searchsorted(m1_smz, tmz - tol, side="left")
                hi = np.searchsorted(m1_smz, tmz + tol, side="right")
                best_wj, best_wh = -1, -1.0
                best_gj, best_gh = -1, -1.0
                for k in range(lo, hi):
                    j = m1_ord[k]
                    if m1_h[j] > best_gh:
                        best_gh = m1_h[j]
                        best_gj = j
                    if abs(m1_rt[j] - trt) <= (0.5 * twin + 0.15) and m1_h[j] > best_wh:
                        best_wh = m1_h[j]
                        best_wj = j
                if best_wj >= 0:
                    win_fid = str(m1_fid[best_wj])
                    win_mz = float(m1_mz[best_wj])
                    win_rt = float(m1_rt[best_wj])
                    win_h = float(m1_h[best_wj])
                if best_gj >= 0:
                    glob_fid = str(m1_fid[best_gj])
                    glob_mz = float(m1_mz[best_gj])
                    glob_rt = float(m1_rt[best_gj])
                    glob_h = float(m1_h[best_gj])

            # Flag whether the scheduled RT window MISSED the strongest true MS1 apex!
            sched_missed_apex = False
            sched_minus_true_rt = np.nan
            if not np.isnan(glob_rt):
                sched_minus_true_rt = round(trt - glob_rt, 4)
                if abs(trt - glob_rt) > (0.5 * twin + 0.15):
                    # Only flag as missed apex if global MS1 peak is >= 5x stronger than any peak inside window
                    if np.isnan(win_h) or glob_h >= 5.0 * win_h:
                        sched_missed_apex = True

            # Never allow off-apex (sched_rt_missed_apex=True) spectra into A_High!
            if sched_missed_apex and meta["quality_tier"] in ("A_High", "B2_LowFrag"):
                meta["quality_tier"] = "C_LowSignal"

            rows.append({
                "polarity": pol,
                "batch": batch_label,
                "contaminant_id": tr["contaminant_id"],
                "raw_compound_name": tr["raw_compound_name"],
                "source_file": src_file,
                "target_mz": round(tmz, 5),
                "precursor_mz": round(obs_pmz, 5),
                "sched_rt_min": round(trt, 4),
                "sched_window_min": round(twin, 3),
                "outside_ms1_scan_range": bool(tr["outside_ms1_scan_range"]),
                "ms1_win_feature_id": win_fid,
                "ms1_win_mz": round(win_mz, 6) if not np.isnan(win_mz) else np.nan,
                "ms1_win_rt_min": round(win_rt, 4) if not np.isnan(win_rt) else np.nan,
                "ms1_win_height": round(win_h, 1) if not np.isnan(win_h) else np.nan,
                "ms1_global_feature_id": glob_fid,
                "ms1_global_rt_min": round(glob_rt, 4) if not np.isnan(glob_rt) else np.nan,
                "ms1_global_height": round(glob_h, 1) if not np.isnan(glob_h) else np.nan,
                "sched_minus_true_rt_min": sched_minus_true_rt,
                "sched_rt_missed_apex": bool(sched_missed_apex),
                "ce": "sHCD30-40-50 (abs V)",
                "n_mono_mz_guarded": n_mono_g,
                **meta,
                "consensus_ms2": json.dumps(cons),
                "apex_ms2": json.dumps(apex),
            })

    df = pd.DataFrame(rows).sort_values(["contaminant_id", "target_mz", "sched_rt_min", "source_file"]).reset_index(drop=True)
    prefix = f"EXP_{pol}_{batch_label}_Tgt_"
    df.insert(0, "ms2_id", [f"{prefix}{i+1:03d}" for i in range(len(df))])
    return df, unassigned_scans


def build_pos_master(e27_df, e30_df):
    """Build master Pos targeted library across E27 + E30 (1 best row per unique scheduled target)."""
    tier_rank = {"A_High": 4, "B2_LowFrag": 3, "B1_Chimeric": 2, "C_LowSignal": 1, "D_NoMS2": 0}
    e27 = e27_df.copy()
    e30 = e30_df.copy()
    e27["tkey"] = e27["contaminant_id"] + "_" + e27["target_mz"].round(4).astype(str) + "_" + e27["sched_rt_min"].round(2).astype(str)
    e30["tkey"] = e30["contaminant_id"] + "_" + e30["target_mz"].round(4).astype(str) + "_" + e30["sched_rt_min"].round(2).astype(str)

    # Deduplicate any accidental duplicate target across B-files within E27 or E30 by best (tier, max_ms1_int, max_ms2_bp)
    def best_per_key(df):
        df["_tr"] = df["quality_tier"].map(tier_rank)
        return df.sort_values(["_tr", "max_ms1_int", "max_ms2_bp"], ascending=False).drop_duplicates("tkey").drop(columns=["_tr"])

    e27_u = best_per_key(e27).set_index("tkey")
    e30_u = best_per_key(e30).set_index("tkey")
    all_keys = sorted(set(e27_u.index) | set(e30_u.index))

    rows = []
    for k in all_keys:
        r27 = e27_u.loc[k] if k in e27_u.index else None
        r30 = e30_u.loc[k] if k in e30_u.index else None
        if r27 is not None and r30 is not None:
            s27 = (tier_rank[r27["quality_tier"]], float(r27["max_ms1_int"]), float(r27["max_ms2_bp"]))
            s30 = (tier_rank[r30["quality_tier"]], float(r30["max_ms1_int"]), float(r30["max_ms2_bp"]))
            chosen = r27.copy() if s27 >= s30 else r30.copy()
            chosen["chosen_batch"] = "E27" if s27 >= s30 else "E30"
            chosen["e27_tier"] = r27["quality_tier"]
            chosen["e30_tier"] = r30["quality_tier"]
        elif r27 is not None:
            chosen = r27.copy()
            chosen["chosen_batch"] = "E27"
            chosen["e27_tier"] = r27["quality_tier"]
            chosen["e30_tier"] = "NotScheduled"
        else:
            chosen = r30.copy()
            chosen["chosen_batch"] = "E30"
            chosen["e27_tier"] = "NotScheduled"
            chosen["e30_tier"] = r30["quality_tier"]
        rows.append(chosen)

    mdf = pd.DataFrame(rows).sort_values(["contaminant_id", "target_mz", "sched_rt_min"]).reset_index(drop=True)
    mdf["batch"] = "E27n30_Master"
    mdf["ms2_id"] = [f"EXP_Pos_Master_Tgt_{i+1:03d}" for i in range(len(mdf))]
    return mdf


def export_library(df, base_name, pol):
    pq_path = os.path.join(OUT_DIR, f"{base_name}.parquet")
    csv_path = os.path.join(OUT_DIR, f"{base_name}.csv")
    msp_path = os.path.join(OUT_DIR, f"{base_name}.msp")

    df.to_parquet(pq_path, index=False)
    df.drop(columns=["apex_ms2"]).to_csv(csv_path, index=False)

    ion_mode = "Positive" if pol == "Pos" else "Negative"
    n_msp = 0
    with open(msp_path, "w", encoding="utf-8") as f:
        for _, r in df.iterrows():
            peaks = json.loads(r["consensus_ms2"])
            if not peaks:
                continue
            n_msp += 1
            pmz = float(r["precursor_mz"])
            rt = float(r["apex_rt_min"]) if pd.notna(r["apex_rt_min"]) else float(r["sched_rt_min"])
            f.write(f"NAME: {r['ms2_id']}_{r['contaminant_id']}_mz{pmz:.4f}_RT{rt:.2f}\n")
            f.write(f"PRECURSORMZ: {pmz:.5f}\n")
            f.write(f"RETENTIONTIME: {rt:.4f}\n")
            f.write(f"IONMODE: {ion_mode}\n")
            f.write("INSTRUMENTTYPE: Orbitrap\n")
            f.write("INSTRUMENT: Thermo Exploris 240\n")
            f.write("COLLISIONENERGY: stepped HCD 30-40-50 eV (absolute)\n")
            f.write(
                f"COMMENT: cid={r['contaminant_id']};tier={r['quality_tier']};"
                f"purity={r['precursor_purity']};low_frag={r['low_frag_flag']};"
                f"chimeric={r['chimeric_flag']};sched_rt={r['sched_rt_min']};"
                f"missed_apex={r['sched_rt_missed_apex']};n_scans={r['n_raw_scans']};"
                f"src={r['source_file']};blank=NO_PAIRED_NOV2024_BLANKS\n"
            )
            f.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                f.write(f"{m:.5f} {i:.3f}\n")
            f.write("\n")
    return pq_path, csv_path, msp_path, n_msp


def audit_library(df):
    n_split20 = 0
    n_above2 = 0
    n_ahigh_viol = 0
    for _, r in df.iterrows():
        pks = json.loads(r["consensus_ms2"])
        pmz = float(r["precursor_mz"])
        mzs = sorted(p[0] for p in pks)
        if any(m > pmz + 2.0001 for m in mzs):
            n_above2 += 1
        if any((mzs[k + 1] - mzs[k]) < 0.0199 for k in range(len(mzs) - 1)):
            n_split20 += 1
        if r["quality_tier"] == "A_High":
            if bool(r["chimeric_flag"]) or bool(r["low_frag_flag"]) or bool(r.get("sched_rt_missed_apex", False)) or len(pks) < 2:
                n_ahigh_viol += 1
    return n_split20, n_above2, n_ahigh_viol


def main():
    t0 = time.time()
    # Clean out old DDA-clustered files if present so directory only has clean targeted outputs
    for old in glob.glob(os.path.join(OUT_DIR, "exploris_*_shcd_library.*")):
        if "_targeted_" not in old:
            os.remove(old)

    pos_e27_files = sorted(glob.glob(os.path.join(RAW_DIR, "Pos_Eppendorf-E27-BX_MS2_sHCD30-40-50_*.raw")))
    pos_e30_files = sorted(glob.glob(os.path.join(RAW_DIR, "Pos_Eppendorf-E30-BX_MS2_sHCD30-40-50_*.raw")))
    neg_e27_files = sorted(glob.glob(os.path.join(RAW_DIR, "Neg_Eppendorf-E27-BX_MS2_sHCD30-40-50_*.raw")))

    inc_cache = os.path.join(CACHE_DIR, "exploris_90_inclusion_lists.csv")
    if os.path.exists(inc_cache):
        inc_all = pd.read_csv(inc_cache)
        print(f"Loaded cached inclusion lists: {len(inc_all)} entries", flush=True)
    else:
        print(f"Extracting embedded TargetedInclusionMassList from {len(pos_e27_files)+len(pos_e30_files)+len(neg_e27_files)} raw files...", flush=True)
        inc_rows = []
        for grp, flist in [("Pos_E27", pos_e27_files), ("Pos_E30", pos_e30_files), ("Neg_E27", neg_e27_files)]:
            for p in flist:
                tgs = parse_inclusion_list_from_raw(p)
                for t in tgs:
                    t["group"] = grp
                inc_rows.extend(tgs)
        inc_all = pd.DataFrame(inc_rows)
        inc_all.to_csv(inc_cache, index=False)
        inc_all.to_csv(os.path.join(OUT_DIR, "exploris_ms2_inclusion_lists.csv"), index=False)
        print(f"Extracted {len(inc_all)} total inclusion entries in {time.time()-t0:.1f}s", flush=True)

    # Ensure inclusion CSV is also in OUT_DIR
    inc_all.to_csv(os.path.join(OUT_DIR, "exploris_ms2_inclusion_lists.csv"), index=False)

    # Load cached MS2 scans from our previous run
    pos_e27_scans = pd.read_parquet(os.path.join(CACHE_DIR, "Pos_E27_raw_scans.parquet")).to_dict("records")
    pos_e30_scans = pd.read_parquet(os.path.join(CACHE_DIR, "Pos_E30_raw_scans.parquet")).to_dict("records")
    neg_e27_scans = pd.read_parquet(os.path.join(CACHE_DIR, "Neg_E27_raw_scans.parquet")).to_dict("records")

    pos_ms1 = pd.read_parquet(os.path.join(STEP2_DIR, "exploris_pos_aligned_ms1.parquet"))
    neg_ms1 = pd.read_parquet(os.path.join(STEP2_DIR, "exploris_neg_aligned_ms1.parquet"))

    e27_pos_df, unm_p27 = build_targeted_library(inc_all[inc_all["group"] == "Pos_E27"], pos_e27_scans, "Pos", "E27", pos_ms1)
    e30_pos_df, unm_p30 = build_targeted_library(inc_all[inc_all["group"] == "Pos_E30"], pos_e30_scans, "Pos", "E30", pos_ms1)
    master_pos_df = build_pos_master(e27_pos_df, e30_pos_df)
    e27_neg_df, unm_n27 = build_targeted_library(inc_all[inc_all["group"] == "Neg_E27"], neg_e27_scans, "Neg", "E27", neg_ms1)

    summary = {"runtime_sec": 0.0, "unassigned_scans": {"Pos_E27": unm_p27, "Pos_E30": unm_p30, "Neg_E27": unm_n27}}
    for name, df, pol in [
        ("exploris_pos_e27_targeted_shcd_library", e27_pos_df, "Pos"),
        ("exploris_pos_e30_targeted_shcd_library", e30_pos_df, "Pos"),
        ("exploris_pos_master_targeted_shcd_library", master_pos_df, "Pos"),
        ("exploris_neg_e27_targeted_shcd_library", e27_neg_df, "Neg"),
    ]:
        pq, csv, msp, n_msp = export_library(df, name, pol)
        n_sp, n_ab, n_av = audit_library(df)
        tcounts = df["quality_tier"].value_counts().to_dict()
        # Ensure all 5 canonical tiers are present in dict for clarity
        full_tiers = {k: int(tcounts.get(k, 0)) for k in ["A_High", "B1_Chimeric", "B2_LowFrag", "C_LowSignal", "D_NoMS2"]}
        summary[name] = {
            "n_targets": len(df),
            "n_msp_entries": n_msp,
            "tier_counts": full_tiers,
            "tier_sum_check": sum(full_tiers.values()) == len(df),
            "n_outside_ms1_scan_range": int(df["outside_ms1_scan_range"].sum()),
            "n_sched_rt_missed_apex": int(df["sched_rt_missed_apex"].sum()),
            "n_mono_mz_guarded_scans": int(df["n_mono_mz_guarded"].sum()),
            "n_dering_suppressed_peaks": int(df["n_dering_suppressed"].sum()),
            "n_rf226_removed_scans": int(df["n_rf226_removed_scans"].sum()),
            "audit_split20mDa_spectra": n_sp,
            "audit_above_prec2Da_spectra": n_ab,
            "audit_ahigh_violations": n_av,
            "median_purity_nonzero": round(float(df["precursor_purity"].dropna().median()), 3),
            "median_n_fragments_nonzero": int(df.loc[df["n_fragments"] > 0, "n_fragments"].median()),
        }
        print(f"\n=== {name} ===")
        print(f"  targets={len(df)} | msp={n_msp} | tiers={full_tiers} (sum_ok={summary[name]['tier_sum_check']})")
        print(f"  outside_scan_range={summary[name]['n_outside_ms1_scan_range']} | sched_rt_missed_apex={summary[name]['n_sched_rt_missed_apex']} | "
              f"mono_guarded={summary[name]['n_mono_mz_guarded_scans']} | dering_supp={summary[name]['n_dering_suppressed_peaks']}")
        print(f"  AUDIT: split20={n_sp}, above2={n_ab}, ahigh_viol={n_av}")

    summary["runtime_sec"] = round(time.time() - t0, 1)
    with open(os.path.join(OUT_DIR, "step3_ms2_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nDone in {time.time()-t0:.1f}s! Unassigned scans: Pos_E27={unm_p27}, Pos_E30={unm_p30}, Neg_E27={unm_n27}")


if __name__ == "__main__":
    main()
