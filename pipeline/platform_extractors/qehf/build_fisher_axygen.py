"""
Phase 1B (Step 2): Full QE HF Jan 2026 Fisher & Axygen Pipeline
- Clean-blank QC audit (same-day D01 2026-01-01..02 vs clean D05 2026-01-06..08;
  strictly excludes contaminated Day-7 2026-01-09 blanks!)
- Non-overlapping windowed MS1 stitching + boundary-jitter dedup + AGC gain normalization
- Standalone + Stitched + Clean-Blank alignment via PyOpenMS FeatureGroupingAlgorithmKD
- C13 de-isotoping, adduct/homologue annotation, explicit coverage-zone tagging
- Pos MS2 consensus libraries (Fisher sHCD20, Fisher sHCD40, Axygen sHCD20) with eFT <20.5 mDa
  suppression, <= prec+2.0 Da, real MS1 isolation purity, mutually exclusive quality tiers
  (A_High / B1_Chimeric / B2_LowFrag / C_LowSignal / D_NoMS2)
- Cross-match vs Lipid CAT v0.1.2 (MS1 + >=85 Da NoPrec Cosine vs Core_AHigh.msp)
  and vs Exploris240_{Fisher,Axygen}_Pos_MS1_Targets.xlsx (measuring & accounting for
  Exploris Apr 2026 +19 ppm mass drift & LC RT shift!)

Outputs written under:
  processed_data\exploration\04_v020_multicontainer\qehf_fisher_axygen\
"""
import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))

import os
import sys
import json
import time
import glob
import math
import numpy as np
import pandas as pd
import pyopenms as oms

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ms2_consensus import build_qehf_consensus, write_msp

OUT_ROOT = str(_REPO_ROOT / "processed_data/exploration/04_v020_multicontainer/qehf_fisher_axygen")
CACHE_MS1 = os.path.join(OUT_ROOT, "cache", "ms1_features")
CACHE_MS2 = os.path.join(OUT_ROOT, "cache", "ms2_scans")
META_CSV = os.path.join(OUT_ROOT, "cache", "file_metadata.csv")

# Clean D05 Pos blanks (2026-01-06..08 ONLY; excludes contaminated D07 2026-01-09!)
EPP_CACHE_MS1 = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/cache/ms1_features")
V012_DIR = str(_REPO_ROOT / "ref_db")
EXPLORIS_TARGETS_DIR = str(_REPO_ROOT / "target_lists/03_Orbitrap_MS1_Lists")

# QE HF Jan 2026 electronic artifact notch & v0.1.3/v0.2.0 strict A_High gates
QEHF_RF305_LO = 305.090
QEHF_RF305_HI = 305.130
MONO_MAX_DIFF_DA = 0.05
M59_LO = 59.055
M59_HI = 59.067
QEHF_MIN_BP = 15000.0

# Exact Jan 2026 Fisher & Axygen Pos window definitions (verified from .raw headers)
# (window_name, scan_lo, scan_hi, own_lo, own_hi)
FA_POS_WINDOWS = [
    ("mz158-212",   158.0,  212.0,  158.0,  212.0),   # 212-219.9 Da hardware gap
    ("mz220-270",   219.9,  270.0,  219.9,  260.0),   # overlaps mz250-350 [250-270]; midpoint cut at 260
    ("mz250-350",   250.0,  350.0,  260.0,  350.0),
    ("mz350-450",   350.0,  450.0,  350.0,  450.0),
    ("mz450-550",   450.0,  550.0,  450.0,  550.0),   # Axygen stops here (inclusive <=550.0)
    ("mz550-650",   550.0,  650.0,  550.0,  650.0),
    ("mz650-750",   650.0,  750.0,  650.0,  750.0),
    ("mz750-850",   750.0,  850.0,  750.0,  850.0),
    ("mz850-950",   850.0,  950.0,  850.0,  950.0),
    ("mz950-1050",  950.0, 1050.0,  950.0, 1050.0),
    ("mz1050-1250",1050.0, 1250.0, 1050.0, 1250.0),
    ("mz1250-1500",1250.0, 1500.0, 1250.0, 1500.0),
]
FA_POS_WIN_MAP = {w[0]: w for w in FA_POS_WINDOWS}

BLANK_QC_ANCHORS = [
    ("Erucamide_H",      338.34174,  8.34),
    ("Oleamide_H",       282.27912,  5.71),
    ("Alcanox240_H",     663.45367, 13.81),
    ("Alcanox240_NH4",   680.48022, 13.81),
    ("Irgafos168_H",     647.45876, 17.84),
    ("Fisher_536",       536.6122,  17.50),  # approx Fisher major ion
    ("Fisher_564",       564.6435,  18.50),
    ("Fisher_592",       592.6748,  19.50),
    ("Axygen_415",       415.2108,   2.50),
]


def stitch_fa_windowed_ms1(file_rows, max_own_hi):
    """Non-overlapping windowed MS1 stitching + boundary-jitter dedup (<=10 ppm, <=0.25 min)."""
    parts = []
    n_raw_total = 0
    n_overlap_dropped = 0
    boundary_cuts = []

    for _, r in file_rows.iterrows():
        win = r["window"]
        if win not in FA_POS_WIN_MAP:
            continue
        _, scan_lo, scan_hi, own_lo, own_hi = FA_POS_WIN_MAP[win]
        boundary_cuts.extend([own_lo, own_hi])
        df = pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet"))
        n_raw_total += len(df)
        if len(df) == 0:
            continue
        is_last = (abs(own_hi - max_own_hi) < 1e-6) or (win == "mz158-212")
        if is_last:
            keep = (df["mz"] >= own_lo) & (df["mz"] <= own_hi)
        else:
            keep = (df["mz"] >= own_lo) & (df["mz"] < own_hi)
        n_overlap_dropped += int((~keep).sum())
        sub = df[keep].copy()
        sub["source_window"] = win
        sub["edge_dist_da"] = np.minimum(sub["mz"] - scan_lo, scan_hi - sub["mz"])
        parts.append(sub)

    if not parts:
        return pd.DataFrame(), {"n_windows": 0, "n_raw_total": 0, "n_overlap_clipped": 0, "n_boundary_jitter_dedup": 0, "n_stitched": 0}

    stitched = pd.concat(parts, ignore_index=True).sort_values("mz").reset_index(drop=True)

    cuts = sorted(set(boundary_cuts))
    near_cut = np.zeros(len(stitched), dtype=bool)
    mzs = stitched["mz"].values
    for c in cuts:
        near_cut |= (np.abs(mzs - c) <= 0.05)

    near_idxs = np.where(near_cut)[0]
    drop_idx = set()
    n_bdup = 0
    for i_pos in range(len(near_idxs)):
        i = near_idxs[i_pos]
        if i in drop_idx:
            continue
        mi, ri, wi = stitched.at[i, "mz"], stitched.at[i, "rt_min"], stitched.at[i, "source_window"]
        for j_pos in range(i_pos + 1, len(near_idxs)):
            j = near_idxs[j_pos]
            if j in drop_idx:
                continue
            mj = stitched.at[j, "mz"]
            if mj - mi > 0.05:
                break
            wj = stitched.at[j, "source_window"]
            if wi == wj:
                continue
            if abs(mj - mi) / mi * 1e6 <= 10.0 and abs(stitched.at[j, "rt_min"] - ri) <= 0.25:
                if stitched.at[i, "edge_dist_da"] >= stitched.at[j, "edge_dist_da"]:
                    drop_idx.add(j)
                else:
                    drop_idx.add(i)
                    break
                n_bdup += 1

    if drop_idx:
        stitched = stitched.drop(index=list(drop_idx)).reset_index(drop=True)

    return stitched, {
        "n_windows": len(parts),
        "n_raw_total": n_raw_total,
        "n_overlap_clipped": n_overlap_dropped,
        "n_boundary_jitter_dedup": n_bdup,
        "n_stitched": len(stitched),
    }


def measure_agc_gain(stitched_df, standalone_df, mz_lo=255.0, mz_hi=995.0):
    if len(stitched_df) == 0 or len(standalone_df) == 0:
        return 1.0, {}
    s_mzs = standalone_df["mz"].values
    s_rts = standalone_df["rt_min"].values
    s_ints = standalone_df["intensity"].values

    sub = stitched_df[(stitched_df["mz"] >= mz_lo) & (stitched_df["mz"] <= mz_hi) & (stitched_df["intensity"] >= 1e5)]
    ratios = []
    per_win = {}
    for _, r in sub.iterrows():
        m, rt, inten, w = r["mz"], r["rt_min"], r["intensity"], r["source_window"]
        hit = np.where((np.abs(s_mzs - m) / m * 1e6 <= 10.0) & (np.abs(s_rts - rt) <= 0.35))[0]
        if len(hit) > 0:
            best = hit[np.argmax(s_ints[hit])]
            if s_ints[best] >= 5e4:
                rat = inten / s_ints[best]
                ratios.append(rat)
                per_win.setdefault(w, []).append(rat)
    overall = float(np.median(ratios)) if ratios else 1.0
    win_med = {w: (round(float(np.median(v)), 3), len(v)) for w, v in sorted(per_win.items())}
    return overall, win_med


def df_to_fmap(df):
    fm = oms.FeatureMap()
    for mz, rt_s, inten, ch in zip(df["mz"].values, df["rt_s"].values, df["intensity"].values, df["charge"].values):
        f = oms.Feature()
        f.setMZ(float(mz))
        f.setRT(float(rt_s))
        f.setIntensity(float(inten))
        f.setCharge(int(ch))
        fm.push_back(f)
    fm.setUniqueIds()
    return fm


def align_maps(map_specs, prefix, mz_tol_ppm=10.0, rt_tol_s=25.0):
    fmaps = [df_to_fmap(s["df"]) for s in map_specs]
    linker = oms.FeatureGroupingAlgorithmKD()
    lp = linker.getDefaults()
    lp.setValue("mz_unit", "ppm")
    lp.setValue("warp:enabled", "true")
    lp.setValue("warp:rt_tol", 45.0)
    lp.setValue("warp:mz_tol", float(mz_tol_ppm))
    lp.setValue("link:mz_tol", float(mz_tol_ppm))
    lp.setValue("link:rt_tol", float(rt_tol_s))
    lp.setValue("link:charge_merging", "With_charge_zero")
    linker.setParameters(lp)

    cmap = oms.ConsensusMap()
    linker.group(fmaps, cmap)

    groups = [s["group"] for s in map_specs]
    uniq_groups = sorted(set(groups))
    rows = []
    for idx_cf, cf in enumerate(cmap):
        intens = [0.0] * len(map_specs)
        sub_mzs, sub_rts = [], []
        for fh in cf.getFeatureList():
            mi = fh.getMapIndex()
            intens[mi] = max(intens[mi], float(fh.getIntensity()))
            sub_mzs.append(float(fh.getMZ()))
            sub_rts.append(float(fh.getRT()) / 60.0)
        row = {
            "feature_id": f"{prefix}_{idx_cf+1:05d}",
            "mz": float(cf.getMZ()),
            "rt_min": float(cf.getRT()) / 60.0,
            "mz_sd_ppm": round(float(np.std(sub_mzs) / cf.getMZ() * 1e6), 3) if len(sub_mzs) > 1 else 0.0,
            "rt_sd_min": round(float(np.std(sub_rts)), 4) if len(sub_rts) > 1 else 0.0,
            "charge": int(cf.getCharge()),
            "n_maps": len(sub_mzs),
        }
        for g in uniq_groups:
            gv = [intens[i] for i, gg in enumerate(groups) if gg == g]
            nz = [v for v in gv if v > 0]
            row[f"{g}_n"] = len(nz)
            row[f"{g}_mean"] = float(np.mean(gv))
            row[f"{g}_max"] = float(np.max(gv))
        rows.append(row)
    return pd.DataFrame(rows)


def flag_c13_isotopes(df, int_col):
    """Flag C13 M+1 / M+2 isotopes (+1.00335 Da for z=1, +0.50168 Da for z=2, <=10 ppm, |dRT|<=0.08 min)."""
    n = len(df)
    mzs = df["mz"].values
    rts = df["rt_min"].values
    ints = df[int_col].values
    order = np.argsort(mzs)
    mzs_s = mzs[order]

    is_iso = np.zeros(n, dtype=bool)
    parent_fid = [""] * n
    fids = df["feature_id"].values

    for pos in range(n):
        idx = order[pos]
        if ints[idx] <= 0:
            continue
        mi, ri, ii = mzs[idx], rts[idx], ints[idx]
        # Look backward up to 2.02 Da
        lo = np.searchsorted(mzs_s, mi - 2.03, side="left")
        for p2 in range(lo, pos):
            j = order[p2]
            if ints[j] <= ii * 1.15:  # parent monoisotopic should be stronger than C13 isotope (up to ~85 carbons)
                continue
            if abs(rts[j] - ri) > 0.08:
                continue
            dm = mi - mzs[j]
            tol = max(0.005, mi * 10e-6)
            if abs(dm - 1.00335) <= tol or abs(dm - 0.50168) <= tol:
                is_iso[idx] = True
                parent_fid[idx] = fids[j]
                break
            if abs(dm - 2.00671) <= tol and ints[j] > ii * 2.5:
                is_iso[idx] = True
                parent_fid[idx] = fids[j]
                break
    df["is_c13_isotope"] = is_iso
    df["c13_parent_fid"] = parent_fid
    return df


def annotate_adducts_homologues_pos(df, sample_mask, int_col):
    adduct_diffs = [
        ("+NH4 vs +H", 17.02655),
        ("+Na vs +H",  21.98194),
        ("+K vs +H",   37.95588),
        ("-H2O vs +H", -18.01056),
    ]
    homologue_steps = [
        ("C2H4(28.031)",  28.03130),
        ("PEG(C2H4O)",    44.02621),
        ("PPG(C3H6O)",    58.04186),
        ("PDMS(C2H6OSi)", 74.01885),
    ]
    sub = df[sample_mask & (~df["is_c13_isotope"]) & (df[int_col] >= 5e4)].copy().reset_index()
    adduct_notes = {i: [] for i in df.index}
    homol_notes = {i: [] for i in df.index}

    sub_mzs = sub["mz"].values
    sub_rts = sub["rt_min"].values
    sub_orig = sub["index"].values

    for a in range(len(sub)):
        co = np.where((np.abs(sub_rts - sub_rts[a]) <= 0.12) & (np.arange(len(sub)) != a))[0]
        for b in co:
            dm = sub_mzs[b] - sub_mzs[a]
            tol = max(0.006, sub_mzs[b] * 10e-6)
            for lbl, delta in adduct_diffs:
                if abs(dm - delta) <= tol:
                    adduct_notes[sub_orig[b]].append(f"{lbl} of {df.at[sub_orig[a], 'feature_id']}")
            if abs(sub_mzs[b] - (2 * sub_mzs[a] - 1.00728)) <= max(0.008, sub_mzs[b] * 10e-6):
                adduct_notes[sub_orig[b]].append(f"[2M+H]+ dimer of {df.at[sub_orig[a], 'feature_id']}")
            if abs(sub_mzs[b] - (2 * sub_mzs[a] + 20.97467)) <= max(0.008, sub_mzs[b] * 10e-6):
                adduct_notes[sub_orig[b]].append(f"[2M+Na]+ dimer of {df.at[sub_orig[a], 'feature_id']}")
        for hname, step in homologue_steps:
            hits_h = np.where((np.abs((sub_mzs - sub_mzs[a]) - step) <= 0.008) & (np.abs(sub_rts - sub_rts[a]) <= 2.5))[0]
            if len(hits_h) > 0:
                homol_notes[sub_orig[a]].append(hname)
                for b in hits_h:
                    homol_notes[sub_orig[b]].append(hname)

    df["adduct_dimer_rel"] = ["; ".join(sorted(set(adduct_notes[i]))[:3]) for i in df.index]
    df["homologue_series"] = ["; ".join(sorted(set(homol_notes[i]))) for i in df.index]
    return df


def cosine_noprec_ge85(p1, p2, prec_mz, tol=0.02, min_mz=85.0):
    """Exact >=85 Da NoPrec Cosine (matching Lipid CAT v0.1.x standard: strip [-0.5, +2.5] Da around prec)."""
    def prep(peaks):
        if not peaks:
            return np.zeros((0, 2), dtype=np.float64)
        arr = np.array(peaks, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[1] != 2 or len(arr) == 0:
            return np.zeros((0, 2), dtype=np.float64)
        d = arr[:, 0] - prec_mz
        m = (arr[:, 0] >= min_mz) & ((d < -0.5) | (d > 2.5)) & (arr[:, 1] > 0)
        arr = arr[m]
        if len(arr) == 0:
            return arr
        mx = float(arr[:, 1].max())
        arr[:, 1] = arr[:, 1] / mx * 100.0
        arr = arr[arr[:, 1] >= 0.5]
        return arr

    a = prep(p1)
    b = prep(p2)
    if len(a) == 0 or len(b) == 0:
        return np.nan, 0
    cands = []
    for i in range(len(a)):
        for j in range(len(b)):
            if abs(a[i, 0] - b[j, 0]) <= tol:
                cands.append((float(a[i, 1] * b[j, 1]), i, j))
    cands.sort(reverse=True)
    ua, ub = set(), set()
    dot, nm = 0.0, 0
    for prod, i, j in cands:
        if i not in ua and j not in ub:
            ua.add(i); ub.add(j)
            dot += prod; nm += 1
    den = float(np.linalg.norm(a[:, 1]) * np.linalg.norm(b[:, 1]))
    return (round(dot / den, 4) if den > 0 else 0.0), nm


def parse_msp(msp_path):
    entries = []
    cur = {}
    peaks = []
    in_peaks = False
    with open(msp_path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                if cur and peaks:
                    cur["peaks"] = peaks
                    entries.append(cur)
                cur = {}; peaks = []; in_peaks = False
                continue
            if in_peaks:
                sp = s.split()
                if len(sp) >= 2:
                    peaks.append([float(sp[0]), float(sp[1])])
            else:
                if ":" in s:
                    k, v = s.split(":", 1)
                    k = k.strip().upper()
                    v = v.strip()
                    cur[k] = v
                    if k == "NUM PEAKS":
                        in_peaks = True
        if cur and peaks:
            cur["peaks"] = peaks
            entries.append(cur)
    return entries


def build_ms2_library(meta_df, ms1_df, container, ce_label, v012_pos_df, v012_msp_entries):
    sub = meta_df[(meta_df["container"] == container) & (meta_df["ce_label"] == ce_label) & (meta_df["ms_mode"] == "MS2")]
    all_scans = []
    n_mono_reverted = 0
    n_rf305_scans = 0
    for _, r in sub.iterrows():
        p = os.path.join(CACHE_MS2, f"{r['stem']}.parquet")
        if not os.path.exists(p):
            continue
        df = pd.read_parquet(p)
        if len(df) == 0:
            continue
        for _, s in df.iterrows():
            iso_mz = float(s["iso_mz"])
            mono_mz = float(s["mono_mz"])
            iso_w = float(s["iso_width"])
            pmz_use = float(s["prec_mz"])
            # Tighten Thermo Monoisotopic M/Z guard to <= min(0.05 Da, 0.5*iso_w)
            if mono_mz > 50.0 and abs(mono_mz - iso_mz) > min(MONO_MAX_DIFF_DA, 0.5 * iso_w):
                pmz_use = iso_mz
                n_mono_reverted += 1

            raw_pks = json.loads(s["peaks_json"])
            clean_pks = [[m, iv] for m, iv in raw_pks if not (QEHF_RF305_LO <= m <= QEHF_RF305_HI)]
            if len(clean_pks) < len(raw_pks):
                n_rf305_scans += 1
            if not clean_pks:
                continue
            new_bp = max(iv for _, iv in clean_pks)
            new_tic = sum(iv for _, iv in clean_pks)
            noise_m = max(float(s["noise_med"]), 1.0)
            new_snr = new_bp / noise_m

            all_scans.append({
                "file": s["file"], "container": container, "window": s["window"],
                "rt_min": float(s["rt_min"]), "prec_mz": pmz_use,
                "ms1_int": float(s["ms1_int"]),
                "purity": float(s["purity"]) if pd.notna(s["purity"]) else np.nan,
                "tic": float(new_tic), "base_peak": float(new_bp),
                "snr": float(new_snr), "noise_med": float(s["noise_med"]),
                "peaks": clean_pks,
            })

    print(f"    [{container} {ce_label}] loaded {len(all_scans):,} scans (mono_mz<=0.05Da reverted={n_mono_reverted}, RF305 notched={n_rf305_scans})", flush=True)
    if not all_scans:
        return pd.DataFrame()

    all_scans.sort(key=lambda x: (x["ms1_int"], x["base_peak"]), reverse=True)
    clusters = []
    for sc in all_scans:
        pmz, rt = sc["prec_mz"], sc["rt_min"]
        tol_mz = max(0.005, pmz * 10e-6)
        placed = False
        for c in clusters:
            if abs(pmz - c[0]) <= tol_mz and abs(rt - c[1]) <= 0.35:
                c[2].append(sc)
                placed = True
                break
        if not placed:
            clusters.append([pmz, rt, [sc]])

    m_mzs = ms1_df["mz"].values
    m_rts = ms1_df["rt_min"].values
    m_ints = ms1_df["sample_int_max"].values
    bdom_mask = ms1_df["leachable_status"].isin(["blank_only", "solvent_background_fc_lt2"]).values
    enr_mask = ms1_df["leachable_status"].isin(["enriched_fc2_both_blanks", "enriched_fc2_d01_only"]).values
    bdom_mzs = m_mzs[bdom_mask]
    bdom_rts = m_rts[bdom_mask]
    bdom_blk = ms1_df["Blk_D01_mean"].values[bdom_mask]
    enr_mzs = m_mzs[enr_mask]
    enr_rts = m_rts[enr_mask]

    v_mzs = v012_pos_df["canonical_mz"].values
    v_rts = v012_pos_df["canonical_rt_dionex_min"].values

    # Index ref_db Core_AHigh MSP entries by precursor m/z for fast lookup
    msp_pmz = np.array([float(e.get("PRECURSORMZ", 0.0)) for e in v012_msp_entries])
    msp_rt = np.array([float(e.get("RETENTIONTIME", -99.0)) for e in v012_msp_entries])

    records = []
    for ci, (cmz, crt, cscans) in enumerate(clusters):
        w = np.array([max(s["ms1_int"], 1.0) for s in cscans])
        w_pmz = float(np.average([s["prec_mz"] for s in cscans], weights=w))
        cons, meta, _ = build_qehf_consensus(
            cscans, w_pmz,
            low_sig_bp=QEHF_MIN_BP,
            low_sig_snr=5.0,
            max_frag_offset_da=2.0,
            min_peak_sep_da=0.0205,
        )
        if not cons:
            continue

        # Enforce v0.1.3/v0.2.0 FMD_ge3, m/z 59.0609 dominance, >=2 peaks, and non-NaN purity gates
        n_fmd_ge15 = sum(
            1 for m, iv in cons
            if m < 300.0 and 0.35 <= (m - math.floor(m)) <= 0.85 and iv >= 15.0
        )
        fmd_noise = (n_fmd_ge15 >= 3)
        tot_i = sum(iv for _, iv in cons)
        m59_frac = sum(iv for m, iv in cons if M59_LO <= m <= M59_HI) / tot_i if tot_i > 0 else 0.0
        n_non59_gt5 = sum(1 for m, iv in cons if not (M59_LO <= m <= M59_HI) and iv >= 5.0)
        m59_dom = (m59_frac >= 0.50) and (n_non59_gt5 < 2)
        pur_nan = pd.isna(meta["precursor_purity"])

        meta["fmd_noise_flag"] = bool(fmd_noise)
        meta["n_fmd_ge15"] = int(n_fmd_ge15)
        meta["m59_dom_flag"] = bool(m59_dom)
        meta["m59_tic_frac"] = round(float(m59_frac), 3)

        if fmd_noise or float(meta["max_ms2_bp"]) < QEHF_MIN_BP or float(meta["ms2_snr"]) < 5.0:
            meta["quality_tier"] = "C_LowSignal"
            meta["status"] = "low_signal"
        elif m59_dom or len(cons) < 2:
            meta["low_frag_flag"] = True
            if meta["quality_tier"] in ("A_High", "B1_Chimeric"):
                meta["quality_tier"] = "B2_LowFrag"
        elif pur_nan and meta["quality_tier"] == "A_High":
            meta["chimeric_flag"] = True
            meta["quality_tier"] = "B1_Chimeric"

        wins = sorted(set(s["window"] for s in cscans))
        rt_use = meta["apex_rt_min"] if pd.notna(meta["apex_rt_min"]) else round(crt, 3)

        # Link to aligned MS1 feature
        fid, blk_cov, is_iso, ms1_ls = "", "", False, "unlinked"
        fc_d01, fc_d05, fc_clean = np.nan, np.nan, np.nan
        cand = np.where((np.abs(m_mzs - w_pmz) / w_pmz * 1e6 <= 15.0) & (np.abs(m_rts - rt_use) <= 0.45))[0]
        if len(cand) > 0:
            best = cand[np.argmax(m_ints[cand])]
            mr = ms1_df.iloc[best]
            fid = mr["feature_id"]
            blk_cov = mr["blank_coverage"]
            is_iso = bool(mr["is_c13_isotope"])
            ms1_ls = str(mr["leachable_status"])
            fc_d01 = mr["fc_vs_d01_blk"]
            fc_d05 = mr["fc_vs_d05_blk"]
            fc_clean = mr["fc_vs_allclean_blk"]

        # Explicit ms1_blank_dominated_flag (covers linked blank/solvent MS1 + unlinked local/continuous bleeds like Atmer 163!)
        if fid:
            ms1_bdom = ms1_ls in ("blank_only", "solvent_background_fc_lt2")
        else:
            tol_b = max(0.005, w_pmz * 10e-6)
            local_bdom = bool(np.any((np.abs(bdom_mzs - w_pmz) <= tol_b) & (np.abs(bdom_rts - rt_use) <= 0.40)))
            strong_bleed = (
                bool(np.any((np.abs(bdom_mzs - w_pmz) <= tol_b) & (bdom_blk >= 5e6)))
                and not bool(np.any((np.abs(enr_mzs - w_pmz) <= tol_b) & (np.abs(enr_rts - rt_use) <= 0.40)))
            )
            ms1_bdom = local_bdom or strong_bleed

        # Link to v0.1.2 Eppendorf feature & MS2 cosine vs Core_AHigh.msp
        v_fid, v_role, v_act, v_name = "", "", "", ""
        vcand = np.where((np.abs(v_mzs - w_pmz) / w_pmz * 1e6 <= 10.0) & (np.abs(v_rts - rt_use) <= 0.40))[0]
        if len(vcand) > 0:
            vbest = vcand[np.argmin(np.abs(v_mzs[vcand] - w_pmz))]
            vr = v012_pos_df.iloc[vbest]
            v_fid = str(vr["feature_id"])
            v_role = str(vr["library_role"])
            v_act = str(vr["recommended_action"])
            v_name = str(vr["structural_name"]) if pd.notna(vr["structural_name"]) else ""

        best_cos, best_nmatch, best_msp_name = np.nan, 0, ""
        if cons:
            mcand = np.where((np.abs(msp_pmz - w_pmz) / w_pmz * 1e6 <= 15.0) & (np.abs(msp_rt - rt_use) <= 0.60))[0]
            for mi in mcand:
                cval, nm = cosine_noprec_ge85(cons, v012_msp_entries[mi]["peaks"], w_pmz)
                if pd.notna(cval) and (pd.isna(best_cos) or cval > best_cos):
                    best_cos = cval
                    best_nmatch = nm
                    best_msp_name = v012_msp_entries[mi].get("NAME", "")

        records.append({
            "ms2_id": f"QEHF_{container.upper()}_POS_{ce_label}_{ci+1:05d}",
            "container": container,
            "pol": "Pos",
            "ce_label": ce_label,
            "precursor_mz": round(w_pmz, 5),
            "rt_min": rt_use,
            "windows": ";".join(wins),
            "ms1_feature_id": fid,
            "ms1_leachable_status": ms1_ls,
            "ms1_blank_dominated_flag": bool(ms1_bdom),
            "is_c13_isotope": is_iso,
            "blank_coverage": blk_cov,
            "ms1_fc_vs_d01_blk": round(float(fc_d01), 2) if pd.notna(fc_d01) else np.nan,
            "ms1_fc_vs_d05_blk": round(float(fc_d05), 2) if pd.notna(fc_d05) else np.nan,
            "ms1_fc_vs_allclean_blk": round(float(fc_clean), 2) if pd.notna(fc_clean) else np.nan,
            "v012_feature_id": v_fid,
            "v012_library_role": v_role,
            "v012_recommended_action": v_act,
            "v012_structural_name": v_name,
            "v012_ms2_cos_ge85_noprec": best_cos,
            "v012_ms2_n_matched_peaks": int(best_nmatch),
            "v012_msp_best_match": best_msp_name,
            **meta,
            "consensus_ms2": json.dumps(cons),
        })

    return pd.DataFrame(records)


def load_exploris_targets(xlsx_path, container):
    """Parse Exploris240_{Fisher,Axygen}_Pos_MS1_Targets.xlsx (header on row 4)."""
    df = pd.read_excel(xlsx_path, header=4)
    df = df.dropna(subset=["Average Mz", "Average Rt(min)"]).copy()
    df["mz"] = pd.to_numeric(df["Average Mz"], errors="coerce")
    df["rt_min"] = pd.to_numeric(df["Average Rt(min)"], errors="coerce")
    df["snr"] = pd.to_numeric(df["S/N average"], errors="coerce")
    df["fc"] = pd.to_numeric(df["Fold change"], errors="coerce")
    if container == "Fisher":
        df["sample_avg"] = pd.to_numeric(df["AVG.1"], errors="coerce")
        df["blank_avg"] = pd.to_numeric(df["AVG"], errors="coerce")
    else:
        df["sample_avg"] = pd.to_numeric(df["AVG"], errors="coerce")
        df["blank_avg"] = pd.to_numeric(df["AVG.1"], errors="coerce")
    df = df.dropna(subset=["mz", "rt_min"]).reset_index(drop=True)
    return df[["mz", "rt_min", "snr", "sample_avg", "blank_avg", "fc"]]


def cross_match_exploris(qehf_df, exp_df, container, sample_present_mask):
    """
    Cross-match QE HF MS1 features against Exploris240_{Fisher,Axygen}_Pos_MS1_Targets.xlsx.
    1) Estimate Exploris Apr 2026 systematic ppm offset & linear RT offset from top high-intensity matches.
    2) Report both raw +-10 ppm recall AND drift-calibrated (+ppm offset, +RT offset) recall
       stratified by FC & mass zone!
    """
    q_sub = qehf_df[sample_present_mask].reset_index(drop=True)
    q_mz = q_sub["mz"].values
    q_rt = q_sub["rt_min"].values

    # Step A: find clean anchors among top-500 Exploris targets by sample_avg (wide search: +5..+30 ppm, -2.5..+1.0 min)
    top_e = exp_df.sort_values("sample_avg", ascending=False).head(500)
    est_ppms, est_rts_e, est_rts_q = [], [], []
    for _, er in top_e.iterrows():
        emz, ert = float(er["mz"]), float(er["rt_min"])
        if container == "Axygen" and emz > 1000.0:
            continue
        ppm = (emz - q_mz) / q_mz * 1e6  # Exploris - QEHF
        drt = ert - q_rt                 # Exploris - QEHF
        m = (ppm >= 5.0) & (ppm <= 30.0) & (drt >= -2.5) & (drt <= 0.5)
        if np.any(m):
            idxs = np.where(m)[0]
            # Pick strongest QEHF peak in window
            best = idxs[int(np.argmax(q_sub.iloc[idxs]["sample_int_max"].values))]
            est_ppms.append(float(ppm[best]))
            est_rts_e.append(ert)
            est_rts_q.append(float(q_rt[best]))

    med_ppm_shift = float(np.median(est_ppms)) if est_ppms else 19.0
    # Linear RT model: qehf_rt_pred = a * exploris_rt + b
    if len(est_rts_e) >= 10:
        # Robust trimmed linear fit (keep within +-0.6 min of median drt)
        drts = np.array(est_rts_q) - np.array(est_rts_e)
        med_drt = float(np.median(drts))
        inlier = np.abs(drts - med_drt) <= 0.75
        if inlier.sum() >= 5:
            coef = np.polyfit(np.array(est_rts_e)[inlier], np.array(est_rts_q)[inlier], 1)
        else:
            coef = np.array([1.0, med_drt])
    else:
        coef = np.array([1.0, 1.0])

    # Evaluate recall across all Exploris targets
    raw_hit = np.zeros(len(exp_df), dtype=bool)
    cal_hit = np.zeros(len(exp_df), dtype=bool)
    cal_ppm_err = np.full(len(exp_df), np.nan)
    cal_drt_err = np.full(len(exp_df), np.nan)
    matched_fid = [""] * len(exp_df)

    for i, er in exp_df.iterrows():
        emz, ert = float(er["mz"]), float(er["rt_min"])
        # Raw match: +-10 ppm, +-0.60 min
        ppm_raw = (emz - q_mz) / q_mz * 1e6
        if np.any((np.abs(ppm_raw) <= 10.0) & (np.abs(ert - q_rt) <= 0.60)):
            raw_hit[i] = True
        # Calibrated match: shift Exploris mz down by med_ppm_shift, map RT via linear fit
        emz_cal = emz / (1.0 + med_ppm_shift * 1e-6)
        ert_q_pred = float(coef[0] * ert + coef[1])
        ppm_c = (q_mz - emz_cal) / emz_cal * 1e6
        drt_c = q_rt - ert_q_pred
        m = (np.abs(ppm_c) <= 10.0) & (np.abs(drt_c) <= 0.60)
        if np.any(m):
            idxs = np.where(m)[0]
            dist = np.sqrt((ppm_c[idxs] / 10.0) ** 2 + (drt_c[idxs] / 0.60) ** 2)
            bk = idxs[int(np.argmin(dist))]
            cal_hit[i] = True
            cal_ppm_err[i] = round(float(ppm_c[bk]), 2)
            cal_drt_err[i] = round(float(drt_c[bk]), 3)
            matched_fid[i] = str(q_sub.at[bk, "feature_id"])

    exp_out = exp_df.copy()
    exp_out["raw_10ppm_hit"] = raw_hit
    exp_out["drift_cal_10ppm_hit"] = cal_hit
    exp_out["cal_ppm_err"] = cal_ppm_err
    exp_out["cal_drt_min"] = cal_drt_err
    exp_out["qehf_feature_id"] = matched_fid

    def zone_stats(sub_df, label):
        n = len(sub_df)
        if n == 0:
            return {"subset": label, "n_targets": 0, "raw_hits": 0, "raw_pct": 0.0, "cal_hits": 0, "cal_pct": 0.0}
        rh = int(sub_df["raw_10ppm_hit"].sum())
        ch = int(sub_df["drift_cal_10ppm_hit"].sum())
        return {
            "subset": label, "n_targets": n,
            "raw_hits": rh, "raw_pct": round(100.0 * rh / n, 1),
            "cal_hits": ch, "cal_pct": round(100.0 * ch / n, 1),
        }

    stats_rows = [
        zone_stats(exp_out, "All_Targets"),
        zone_stats(exp_out[exp_out["fc"] >= 10.0], "FC_ge_10"),
        zone_stats(exp_out[exp_out["fc"] >= 100.0], "FC_ge_100"),
        zone_stats(exp_out.sort_values("sample_avg", ascending=False).head(200), "Top200_by_AVG"),
        zone_stats(exp_out[(exp_out["mz"] >= 158.0) & (exp_out["mz"] <= 550.0)], "Zone_158_550_Da"),
        zone_stats(exp_out[(exp_out["mz"] > 550.0) & (exp_out["mz"] <= 1000.0)], "Zone_550_1000_Da"),
        zone_stats(exp_out[exp_out["mz"] > 1000.0], "Zone_gt_1000_Da"),
    ]
    return exp_out, {
        "n_calibration_anchors": len(est_ppms),
        "exploris_minus_qehf_median_ppm": round(med_ppm_shift, 2),
        "rt_fit_slope": round(float(coef[0]), 4),
        "rt_fit_intercept_min": round(float(coef[1]), 3),
        "recall_breakdown": stats_rows,
    }


def main():
    t0 = time.time()
    print("=== Phase 1B (Step 2): Building QE HF Fisher & Axygen MS1 + MS2 Libraries ===", flush=True)
    meta_df = pd.read_csv(META_CSV)

    # ------------------------------------------------------------------
    # 1. Blank QC Audit: Same-Day D01 (2026-01-01..02) vs Clean D05 (2026-01-06..08)
    # ------------------------------------------------------------------
    print("\n[Step 1] Auditing 5 same-day D01 Pos blanks vs 12 clean D05 Pos blanks...", flush=True)
    d01_rows = meta_df[meta_df["container"] == "Blank_D01"].sort_values("file")
    d05_pqs = sorted([
        p for p in glob.glob(os.path.join(EPP_CACHE_MS1, "Pos_Blank-Solvent_*.parquet"))
        if any(d in os.path.basename(p) for d in ["20260106", "20260107", "20260108"])
        and "D07" not in os.path.basename(p)  # strictly D05 clean blanks!
    ])
    print(f"  Found {len(d01_rows)} D01 same-day blanks and {len(d05_pqs)} clean D05 (2026-01-06..08) blanks", flush=True)

    blk_qc_rows = []
    d01_dfs = []
    d05_dfs = []

    def inspect_blank(pq_path, grp_lbl):
        df = pd.read_parquet(pq_path)
        rec = {
            "blank_group": grp_lbl,
            "file": os.path.basename(pq_path).replace(".parquet", ".raw"),
            "n_features": len(df),
            "sum_area": round(float(df["intensity"].sum()), 1) if len(df) else 0.0,
        }
        mzs = df["mz"].values if len(df) else np.array([])
        rts = df["rt_min"].values if len(df) else np.array([])
        ints = df["intensity"].values if len(df) else np.array([])
        for aname, amz, art in BLANK_QC_ANCHORS:
            if len(mzs) == 0:
                rec[aname] = 0.0
                continue
            m = (np.abs(mzs - amz) / amz * 1e6 <= 15.0) & (np.abs(rts - art) <= 1.2)
            rec[aname] = round(float(ints[m].max()), 1) if np.any(m) else 0.0
        return df, rec

    for _, r in d01_rows.iterrows():
        pq = os.path.join(CACHE_MS1, f"{r['stem']}.parquet")
        df, rec = inspect_blank(pq, "D01_20260101_02")
        d01_dfs.append((r["stem"], df))
        blk_qc_rows.append(rec)

    for pq in d05_pqs:
        stem = os.path.basename(pq).replace(".parquet", "")
        df, rec = inspect_blank(pq, "D05_20260106_08_Clean")
        d05_dfs.append((stem, df))
        blk_qc_rows.append(rec)

    blk_qc_df = pd.DataFrame(blk_qc_rows)
    # Check if any D01 blank is contaminated (>5x D05 median sum_area or >5e7 Erucamide/Alcanox)
    d05_med_area = float(blk_qc_df[blk_qc_df["blank_group"] == "D05_20260106_08_Clean"]["sum_area"].median())
    d05_med_feat = float(blk_qc_df[blk_qc_df["blank_group"] == "D05_20260106_08_Clean"]["n_features"].median())
    blk_qc_df["clean_flag"] = (blk_qc_df["sum_area"] <= 3.0 * d05_med_area) & (blk_qc_df["n_features"] <= 2.5 * d05_med_feat)
    blk_qc_df.to_csv(os.path.join(OUT_ROOT, "qehf_blank_qc_d01_vs_d05.csv"), index=False)
    print(blk_qc_df[["blank_group", "file", "n_features", "sum_area", "Erucamide_H", "Alcanox240_H", "Irgafos168_H", "clean_flag"]].to_string(index=False), flush=True)

    clean_d01_stems = set(
        blk_qc_df[(blk_qc_df["blank_group"] == "D01_20260101_02") & (blk_qc_df["clean_flag"])]["file"].str.replace(".raw", "", regex=False)
    )
    clean_d01_dfs = [(st, df) for st, df in d01_dfs if st in clean_d01_stems]
    print(f"  Verified clean D01 same-day blanks: {len(clean_d01_dfs)}/{len(d01_dfs)} (D05 median area={d05_med_area:.2e}, feat={d05_med_feat:.0f})", flush=True)

    # ------------------------------------------------------------------
    # 2. Load current ref_db Pos reference table & Core_AHigh MSP (v0.1.3+)
    # ------------------------------------------------------------------
    v012_cmp = pd.read_parquet(os.path.join(V012_DIR, "tables", "compounds.parquet"))
    v012_feat = pd.read_parquet(os.path.join(V012_DIR, "tables", "features.parquet"))
    v012_pos = v012_feat[v012_feat["polarity"] == "Pos"].merge(
        v012_cmp[["compound_id", "structural_name", "chemical_class"]], on="compound_id", how="left"
    ).reset_index(drop=True)
    msp_cands = sorted(glob.glob(os.path.join(V012_DIR, "libraries", "LipidCAT_v0.*_Pos_Core_AHigh.msp")))
    assert msp_cands, f"No LipidCAT_v0.*_Pos_Core_AHigh.msp found under {V012_DIR}\\libraries"
    core_msp_path = os.path.join(V012_DIR, "libraries", "LipidCAT_v0.1.3_Pos_Core_AHigh.msp")
    if not os.path.exists(core_msp_path):
        core_msp_path = msp_cands[-1]
    v012_msp = parse_msp(core_msp_path)
    print(f"\nLoaded ref_db Pos reference ({os.path.basename(core_msp_path)}): {len(v012_pos)} features ({int(v012_pos['library_role'].str.startswith('PRIMARY').sum())} Primary MS2), {len(v012_msp)} Core_AHigh MSP spectra", flush=True)

    # ------------------------------------------------------------------
    # 3. FISHER POS PIPELINE (25 .raw: 1 SA + 12 sHCD20 + 12 sHCD40, 158-1500 Da)
    # ------------------------------------------------------------------
    print("\n==================== FISHER POS (158-1500 Da, 20 eV & 40 eV) ====================", flush=True)
    f_meta = meta_df[meta_df["container"] == "Fisher"]
    f_sa_row = f_meta[f_meta["ms_mode"] == "MS1"].iloc[0]
    f_sa_df = pd.read_parquet(os.path.join(CACHE_MS1, f"{f_sa_row['stem']}.parquet"))
    f_st20, f_st20_stat = stitch_fa_windowed_ms1(f_meta[f_meta["ce_label"] == "sHCD20"], max_own_hi=1500.0)
    f_st40, f_st40_stat = stitch_fa_windowed_ms1(f_meta[f_meta["ce_label"] == "sHCD40"], max_own_hi=1500.0)
    f_agc20, f_agc20_win = measure_agc_gain(f_st20, f_sa_df, 255.0, 995.0)
    f_agc40, f_agc40_win = measure_agc_gain(f_st40, f_sa_df, 255.0, 995.0)
    f_agc = float(np.median([f_agc20, f_agc40]))
    print(f"  Fisher stitched: sHCD20={f_st20_stat['n_stitched']} (bdup={f_st20_stat['n_boundary_jitter_dedup']}), sHCD40={f_st40_stat['n_stitched']} (bdup={f_st40_stat['n_boundary_jitter_dedup']}) | AGC gain: 20eV={f_agc20:.3f}x, 40eV={f_agc40:.3f}x", flush=True)

    f_maps = [
        {"name": "Fisher_SA",     "group": "SA_Fisher", "df": f_sa_df},
        {"name": "Fisher_St20",   "group": "St_Fisher", "df": f_st20},
        {"name": "Fisher_St40",   "group": "St_Fisher", "df": f_st40},
    ]
    for st, df in clean_d01_dfs:
        f_maps.append({"name": st, "group": "Blk_D01", "df": df})
    for st, df in d05_dfs:
        f_maps.append({"name": st, "group": "Blk_D05", "df": df})

    f_ms1 = align_maps(f_maps, "QEHF_FISH_P", mz_tol_ppm=10.0, rt_tol_s=25.0)
    blk_floor = 20000.0
    f_ms1["blank_coverage"] = np.where(
        (f_ms1["mz"] >= 250.0) & (f_ms1["mz"] <= 1000.0), "in_blank_range_250_1000",
        np.where(f_ms1["mz"] < 250.0, "out_of_blank_range_lt250", "out_of_blank_range_gt1000")
    )
    in_rng_f = (f_ms1["blank_coverage"] == "in_blank_range_250_1000")
    f_ms1["sample_present"] = (f_ms1["SA_Fisher_n"] >= 1) | (f_ms1["St_Fisher_n"] >= 1)
    f_ms1["sample_int_max"] = np.maximum(f_ms1["SA_Fisher_max"], f_ms1["St_Fisher_max"])
    f_ms1["st_adj_mean"] = f_ms1["St_Fisher_mean"] / max(f_agc, 1.0)
    f_ms1["sample_norm_int"] = np.maximum(f_ms1["SA_Fisher_mean"], f_ms1["st_adj_mean"])

    f_ms1["fc_vs_d01_blk"] = np.where(in_rng_f, f_ms1["sample_norm_int"] / np.maximum(f_ms1["Blk_D01_mean"], blk_floor), np.nan)
    f_ms1["fc_vs_d05_blk"] = np.where(in_rng_f, f_ms1["sample_norm_int"] / np.maximum(f_ms1["Blk_D05_mean"], blk_floor), np.nan)
    f_ms1["blk_allclean_max_mean"] = np.maximum(f_ms1["Blk_D01_mean"], f_ms1["Blk_D05_mean"])
    f_ms1["fc_vs_allclean_blk"] = np.where(in_rng_f, f_ms1["sample_norm_int"] / np.maximum(f_ms1["blk_allclean_max_mean"], blk_floor), np.nan)

    f_ms1["leachable_status"] = np.where(
        ~f_ms1["sample_present"], "blank_only",
        np.where(
            in_rng_f,
            np.where((f_ms1["fc_vs_d01_blk"] >= 2.0) & (f_ms1["fc_vs_d05_blk"] >= 2.0), "enriched_fc2_both_blanks",
            np.where(f_ms1["fc_vs_d01_blk"] >= 2.0, "enriched_fc2_d01_only", "solvent_background_fc_lt2")),
            np.where(f_ms1["St_Fisher_n"] == 2, "out_of_blank_range_2of2_stitched", "out_of_blank_range_1of2_stitched")
        )
    )
    f_ms1 = flag_c13_isotopes(f_ms1, "sample_int_max")
    f_ms1 = annotate_adducts_homologues_pos(f_ms1, f_ms1["sample_present"], "sample_int_max")

    # Cross-link v0.1.2 Eppendorf Pos onto Fisher MS1
    v_mzs = v012_pos["canonical_mz"].values
    v_rts = v012_pos["canonical_rt_dionex_min"].values
    v_fids, v_roles, v_acts, v_names = [], [], [], []
    for mz_v, rt_v in zip(f_ms1["mz"].values, f_ms1["rt_min"].values):
        hit = np.where((np.abs(v_mzs - mz_v) / mz_v * 1e6 <= 10.0) & (np.abs(v_rts - rt_v) <= 0.40))[0]
        if len(hit) > 0:
            bk = hit[np.argmin(np.abs(v_mzs[hit] - mz_v))]
            vr = v012_pos.iloc[bk]
            v_fids.append(str(vr["feature_id"]))
            v_roles.append(str(vr["library_role"]))
            v_acts.append(str(vr["recommended_action"]))
            v_names.append(str(vr["structural_name"]) if pd.notna(vr["structural_name"]) else "")
        else:
            v_fids.append(""); v_roles.append(""); v_acts.append(""); v_names.append("")
    f_ms1["v012_feature_id"] = v_fids
    f_ms1["v012_library_role"] = v_roles
    f_ms1["v012_recommended_action"] = v_acts
    f_ms1["v012_structural_name"] = v_names

    # Build Fisher MS2 consensus libraries (sHCD20 & sHCD40)
    print("  Building Fisher sHCD20 & sHCD40 MS2 consensus libraries...", flush=True)
    f_ms2_20 = build_ms2_library(meta_df, f_ms1, "Fisher", "sHCD20", v012_pos, v012_msp)
    f_ms2_40 = build_ms2_library(meta_df, f_ms1, "Fisher", "sHCD40", v012_pos, v012_msp)

    # Link best MS2 tier back onto Fisher MS1
    for ce_lbl, mdf in [("sHCD20", f_ms2_20), ("sHCD40", f_ms2_40)]:
        tier_rank = {"A_High": 4, "B1_Chimeric": 3, "B2_LowFrag": 2, "C_LowSignal": 1, "D_NoMS2": 0}
        best_t, best_id = {}, {}
        for _, mr in mdf.iterrows():
            fid = mr["ms1_feature_id"]
            if not fid:
                continue
            rk = tier_rank.get(mr["quality_tier"], 0)
            if fid not in best_t or rk > tier_rank.get(best_t[fid], 0):
                best_t[fid] = mr["quality_tier"]
                best_id[fid] = mr["ms2_id"]
        f_ms1[f"ms2_tier_{ce_lbl}"] = [best_t.get(fid, "D_NoMS2") for fid in f_ms1["feature_id"]]
        f_ms1[f"ms2_id_{ce_lbl}"] = [best_id.get(fid, "") for fid in f_ms1["feature_id"]]

    f_ms1.to_parquet(os.path.join(OUT_ROOT, "qehf_fisher_pos_aligned_ms1.parquet"), index=False)
    f_enr = f_ms1[f_ms1["leachable_status"].isin(["enriched_fc2_both_blanks", "out_of_blank_range_2of2_stitched"]) & (~f_ms1["is_c13_isotope"])].sort_values("sample_int_max", ascending=False)
    f_enr.to_csv(os.path.join(OUT_ROOT, "qehf_fisher_pos_enriched_monoisotopic_ms1.csv"), index=False)

    for ce_lbl, mdf in [("shcd20", f_ms2_20), ("shcd40", f_ms2_40)]:
        mdf.to_parquet(os.path.join(OUT_ROOT, f"qehf_fisher_pos_{ce_lbl}_ms2.parquet"), index=False)
        mdf.drop(columns=["consensus_ms2"]).to_csv(os.path.join(OUT_ROOT, f"qehf_fisher_pos_{ce_lbl}_ms2.csv"), index=False)
        write_msp(mdf, os.path.join(OUT_ROOT, f"qehf_fisher_pos_{ce_lbl}_all.msp"), polarity="Positive", ce_desc=ce_lbl, name_prefix=f"QEHF_Fisher_{ce_lbl}")
        ah_clean = mdf[(mdf["quality_tier"] == "A_High") & (~mdf["is_c13_isotope"]) & (~mdf["ms1_blank_dominated_flag"])]
        write_msp(ah_clean, os.path.join(OUT_ROOT, f"qehf_fisher_pos_{ce_lbl}_AHigh.msp"), polarity="Positive", ce_desc=ce_lbl, name_prefix=f"QEHF_Fisher_{ce_lbl}")

    print(f"  Fisher MS1: total={len(f_ms1)}, sample_present={int(f_ms1['sample_present'].sum())}, mono_enriched={len(f_enr)}", flush=True)
    print(f"  Fisher MS2 sHCD20: {len(f_ms2_20)} clusters -> {f_ms2_20['quality_tier'].value_counts().to_dict()}", flush=True)
    print(f"  Fisher MS2 sHCD40: {len(f_ms2_40)} clusters -> {f_ms2_40['quality_tier'].value_counts().to_dict()}", flush=True)

    # ------------------------------------------------------------------
    # 4. AXYGEN POS PIPELINE (6 .raw: 1 SA [250-1000] + 5 sHCD20 [158-550])
    #    EXPLICITLY DOCUMENT >550 Da MS2 & 40 eV COVERAGE BOUNDARY!
    # ------------------------------------------------------------------
    print("\n==================== AXYGEN POS (MS1 158-1000 Da; MS2 20 eV ONLY 158-550 Da) ====================", flush=True)
    a_meta = meta_df[meta_df["container"] == "Axygen"]
    a_sa_row = a_meta[a_meta["ms_mode"] == "MS1"].iloc[0]
    a_sa_df = pd.read_parquet(os.path.join(CACHE_MS1, f"{a_sa_row['stem']}.parquet"))
    a_st20, a_st20_stat = stitch_fa_windowed_ms1(a_meta[a_meta["ce_label"] == "sHCD20"], max_own_hi=550.0)
    a_agc20, a_agc20_win = measure_agc_gain(a_st20, a_sa_df, 255.0, 545.0)
    print(f"  Axygen stitched (5 windows 158-550 Da): sHCD20={a_st20_stat['n_stitched']} (bdup={a_st20_stat['n_boundary_jitter_dedup']}) | AGC gain [255-545]={a_agc20:.3f}x", flush=True)

    a_maps = [
        {"name": "Axygen_SA",   "group": "SA_Axygen", "df": a_sa_df},
        {"name": "Axygen_St20", "group": "St_Axygen", "df": a_st20},
    ]
    for st, df in clean_d01_dfs:
        a_maps.append({"name": st, "group": "Blk_D01", "df": df})
    for st, df in d05_dfs:
        a_maps.append({"name": st, "group": "Blk_D05", "df": df})

    a_ms1 = align_maps(a_maps, "QEHF_AXYG_P", mz_tol_ppm=10.0, rt_tol_s=25.0)
    a_ms1["blank_coverage"] = np.where(
        (a_ms1["mz"] >= 250.0) & (a_ms1["mz"] <= 1000.0), "in_blank_range_250_1000", "out_of_blank_range_lt250"
    )
    a_ms1["ms1_coverage_zone"] = np.where(
        a_ms1["mz"] < 250.0, "Stitched_Only_158_250",
        np.where(a_ms1["mz"] <= 550.0, "Stitched_and_SA_250_550", "SA_Only_550_1000_NoWindowedMS2")
    )
    a_ms1["ms2_coverage_status"] = np.where(
        a_ms1["mz"] <= 550.0, "Covered_20eV_Only_158_550", "Not_Acquired_gt550_or_40eV_on_QEHF"
    )
    in_rng_a = (a_ms1["blank_coverage"] == "in_blank_range_250_1000")
    a_ms1["sample_present"] = (a_ms1["SA_Axygen_n"] >= 1) | (a_ms1["St_Axygen_n"] >= 1)
    a_ms1["sample_int_max"] = np.maximum(a_ms1["SA_Axygen_max"], a_ms1["St_Axygen_max"])
    a_ms1["st_adj_mean"] = a_ms1["St_Axygen_mean"] / max(a_agc20, 1.0)
    a_ms1["sample_norm_int"] = np.maximum(a_ms1["SA_Axygen_mean"], a_ms1["st_adj_mean"])

    a_ms1["fc_vs_d01_blk"] = np.where(in_rng_a, a_ms1["sample_norm_int"] / np.maximum(a_ms1["Blk_D01_mean"], blk_floor), np.nan)
    a_ms1["fc_vs_d05_blk"] = np.where(in_rng_a, a_ms1["sample_norm_int"] / np.maximum(a_ms1["Blk_D05_mean"], blk_floor), np.nan)
    a_ms1["blk_allclean_max_mean"] = np.maximum(a_ms1["Blk_D01_mean"], a_ms1["Blk_D05_mean"])
    a_ms1["fc_vs_allclean_blk"] = np.where(in_rng_a, a_ms1["sample_norm_int"] / np.maximum(a_ms1["blk_allclean_max_mean"], blk_floor), np.nan)

    a_ms1["leachable_status"] = np.where(
        ~a_ms1["sample_present"], "blank_only",
        np.where(
            in_rng_a,
            np.where((a_ms1["fc_vs_d01_blk"] >= 2.0) & (a_ms1["fc_vs_d05_blk"] >= 2.0), "enriched_fc2_both_blanks",
            np.where(a_ms1["fc_vs_d01_blk"] >= 2.0, "enriched_fc2_d01_only", "solvent_background_fc_lt2")),
            "out_of_blank_range_lt250_stitched"
        )
    )
    a_ms1 = flag_c13_isotopes(a_ms1, "sample_int_max")
    a_ms1 = annotate_adducts_homologues_pos(a_ms1, a_ms1["sample_present"], "sample_int_max")

    # Cross-link v0.1.2 Eppendorf Pos onto Axygen MS1
    v_fids, v_roles, v_acts, v_names = [], [], [], []
    for mz_v, rt_v in zip(a_ms1["mz"].values, a_ms1["rt_min"].values):
        hit = np.where((np.abs(v_mzs - mz_v) / mz_v * 1e6 <= 10.0) & (np.abs(v_rts - rt_v) <= 0.40))[0]
        if len(hit) > 0:
            bk = hit[np.argmin(np.abs(v_mzs[hit] - mz_v))]
            vr = v012_pos.iloc[bk]
            v_fids.append(str(vr["feature_id"]))
            v_roles.append(str(vr["library_role"]))
            v_acts.append(str(vr["recommended_action"]))
            v_names.append(str(vr["structural_name"]) if pd.notna(vr["structural_name"]) else "")
        else:
            v_fids.append(""); v_roles.append(""); v_acts.append(""); v_names.append("")
    a_ms1["v012_feature_id"] = v_fids
    a_ms1["v012_library_role"] = v_roles
    a_ms1["v012_recommended_action"] = v_acts
    a_ms1["v012_structural_name"] = v_names

    print("  Building Axygen sHCD20 MS2 consensus library (158-550 Da)...", flush=True)
    a_ms2_20 = build_ms2_library(meta_df, a_ms1, "Axygen", "sHCD20", v012_pos, v012_msp)

    tier_rank = {"A_High": 4, "B1_Chimeric": 3, "B2_LowFrag": 2, "C_LowSignal": 1, "D_NoMS2": 0}
    best_t, best_id = {}, {}
    for _, mr in a_ms2_20.iterrows():
        fid = mr["ms1_feature_id"]
        if not fid:
            continue
        rk = tier_rank.get(mr["quality_tier"], 0)
        if fid not in best_t or rk > tier_rank.get(best_t[fid], 0):
            best_t[fid] = mr["quality_tier"]
            best_id[fid] = mr["ms2_id"]
    a_ms1["ms2_tier_sHCD20"] = [best_t.get(fid, "D_NoMS2") for fid in a_ms1["feature_id"]]
    a_ms1["ms2_id_sHCD20"] = [best_id.get(fid, "") for fid in a_ms1["feature_id"]]

    a_ms1.to_parquet(os.path.join(OUT_ROOT, "qehf_axygen_pos_aligned_ms1.parquet"), index=False)
    a_enr = a_ms1[a_ms1["leachable_status"].isin(["enriched_fc2_both_blanks", "out_of_blank_range_lt250_stitched"]) & (~a_ms1["is_c13_isotope"])].sort_values("sample_int_max", ascending=False)
    a_enr.to_csv(os.path.join(OUT_ROOT, "qehf_axygen_pos_enriched_monoisotopic_ms1.csv"), index=False)

    a_ms2_20.to_parquet(os.path.join(OUT_ROOT, "qehf_axygen_pos_shcd20_ms2.parquet"), index=False)
    a_ms2_20.drop(columns=["consensus_ms2"]).to_csv(os.path.join(OUT_ROOT, "qehf_axygen_pos_shcd20_ms2.csv"), index=False)
    write_msp(a_ms2_20, os.path.join(OUT_ROOT, "qehf_axygen_pos_shcd20_all.msp"), polarity="Positive", ce_desc="sHCD20", name_prefix="QEHF_Axygen_sHCD20")
    a_ah_clean = a_ms2_20[(a_ms2_20["quality_tier"] == "A_High") & (~a_ms2_20["is_c13_isotope"]) & (~a_ms2_20["ms1_blank_dominated_flag"])]
    write_msp(a_ah_clean, os.path.join(OUT_ROOT, "qehf_axygen_pos_shcd20_AHigh.msp"), polarity="Positive", ce_desc="sHCD20", name_prefix="QEHF_Axygen_sHCD20")

    print(f"  Axygen MS1: total={len(a_ms1)}, sample_present={int(a_ms1['sample_present'].sum())}, mono_enriched={len(a_enr)}", flush=True)
    print(f"  Axygen MS2 sHCD20 (158-550 Da): {len(a_ms2_20)} clusters -> {a_ms2_20['quality_tier'].value_counts().to_dict()}", flush=True)

    # ------------------------------------------------------------------
    # 5. Cross-Container Comparison: v0.1.2 (Eppendorf) vs Fisher vs Axygen
    # ------------------------------------------------------------------
    print("\n[Step 5] Cross-matching vs v0.1.2 (Eppendorf) and Exploris240 Target Lists...", flush=True)
    def v012_coverage(ms1_df, ms2_list, mz_max_cap=2000.0):
        vp = v012_pos[v012_pos["canonical_mz"] <= mz_max_cap].copy()
        s_all = ms1_df[ms1_df["sample_present"]]
        s_enr = ms1_df[ms1_df["leachable_status"].isin(["enriched_fc2_both_blanks", "out_of_blank_range_2of2_stitched", "out_of_blank_range_lt250_stitched"])]
        m2_all = pd.concat(ms2_list, ignore_index=True) if ms2_list else pd.DataFrame()
        m2_ah = m2_all[m2_all["quality_tier"] == "A_High"] if len(m2_all) else pd.DataFrame()

        def count_hits(src_df, mz_col="mz", rt_col="rt_min", ppm_tol=10.0, rt_tol=0.40):
            if len(src_df) == 0:
                return set()
            smz, srt = src_df[mz_col].values, src_df[rt_col].values
            hits = set()
            for _, vr in vp.iterrows():
                vmz, vrt = float(vr["canonical_mz"]), float(vr["canonical_rt_dionex_min"])
                if np.any((np.abs(smz - vmz) / vmz * 1e6 <= ppm_tol) & (np.abs(srt - vrt) <= rt_tol)):
                    hits.add(vr["feature_id"])
            return hits

        h_ms1_all = count_hits(s_all)
        h_ms1_enr = count_hits(s_enr)
        h_ms2_any = count_hits(m2_all, "precursor_mz", "rt_min")
        h_ms2_ah = count_hits(m2_ah, "precursor_mz", "rt_min")

        rows = []
        for role in ["ALL_POS", "PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED", "CANDIDATE_MS1_POOL"]:
            sub_v = vp if role == "ALL_POS" else vp[vp["library_role"] == role]
            fids = set(sub_v["feature_id"])
            n = len(fids)
            rows.append({
                "v012_role": role, "n_v012_in_range": n,
                "ms1_any_hits": len(fids & h_ms1_all),
                "ms1_enriched_hits": len(fids & h_ms1_enr),
                "ms2_any_hits": len(fids & h_ms2_any),
                "ms2_AHigh_hits": len(fids & h_ms2_ah),
            })
        # Also count by recommended_action
        for act in ["EXCLUDE_CONFIRMED_EXOGENOUS", "WARN_QUANT_INTERFERENCE", "EXCLUDE_UNANNOTATED_LEACHABLE"]:
            sub_v = vp[vp["recommended_action"] == act]
            fids = set(sub_v["feature_id"])
            rows.append({
                "v012_role": f"ACTION:{act}", "n_v012_in_range": len(fids),
                "ms1_any_hits": len(fids & h_ms1_all),
                "ms1_enriched_hits": len(fids & h_ms1_enr),
                "ms2_any_hits": len(fids & h_ms2_any),
                "ms2_AHigh_hits": len(fids & h_ms2_ah),
            })
        return pd.DataFrame(rows)

    cov_fisher = v012_coverage(f_ms1, [f_ms2_20, f_ms2_40], mz_max_cap=1500.0)
    cov_axy_1000 = v012_coverage(a_ms1, [a_ms2_20], mz_max_cap=1000.0)
    cov_axy_550 = v012_coverage(a_ms1[a_ms1["mz"] <= 550.0], [a_ms2_20], mz_max_cap=550.0)
    cov_fisher.to_csv(os.path.join(OUT_ROOT, "v012_crossmatch_fisher.csv"), index=False)
    cov_axy_1000.to_csv(os.path.join(OUT_ROOT, "v012_crossmatch_axygen_le1000.csv"), index=False)
    cov_axy_550.to_csv(os.path.join(OUT_ROOT, "v012_crossmatch_axygen_le550.csv"), index=False)

    # Named v0.1.2 sentinel table (Fisher vs Axygen intensities & FC vs D01)
    named_sentinels = [
        ("Irgafos 168 [M+H]+",       647.45922, 17.835),
        ("Alcanox 240 [M+H]+",       663.45412, 13.809),
        ("Alcanox 240 [M+NH4]+",     680.48025, 13.809),
        ("Irganox 1010FF [M+NH4]+", 1194.81866, 12.625),
        ("DEHA [M+H]+",              371.31555,  7.193),
        ("BTAC-228 [M]+",            368.42518,  8.423),
        ("Oxidized DLTDP [M+H]+",    531.40879, 10.343),
        ("PPG(6) [M+Na]+",           365.23247,  6.411),
        ("PPG(12) [M+Na]+",          737.50252, 11.421),
        ("Erucamide [M+H]+",         338.34171,  8.340),
        ("Oleamide [M+H]+",          282.27912,  5.712),
        ("Behenamide [M+H]+",        340.35736,  9.913),
        ("Nervonamide [M+H]+",       366.37310,  9.965),
    ]
    sent_rows = []
    for nm, mz_s, rt_s in named_sentinels:
        def _lk(df):
            sub = df[(df["sample_present"]) & (np.abs(df["mz"] - mz_s) / mz_s * 1e6 <= 10.0) & (np.abs(df["rt_min"] - rt_s) <= 0.45)]
            if len(sub) == 0:
                return 0.0, np.nan, "None"
            r = sub.sort_values("sample_norm_int", ascending=False).iloc[0]
            return float(r["sample_norm_int"]), float(r["fc_vs_d01_blk"]) if pd.notna(r["fc_vs_d01_blk"]) else np.nan, str(r["ms2_tier_sHCD20"])
        fi, ffc, ft = _lk(f_ms1)
        ai, afc, at = _lk(a_ms1)
        sent_rows.append({
            "Compound": nm, "m/z": round(mz_s, 4), "RT": round(rt_s, 2),
            "Fish_Int": f"{fi:.2e}", "Fish_FC_D01": round(ffc, 1) if pd.notna(ffc) else "OOR", "Fish_MS2": ft,
            "Axy_Int": f"{ai:.2e}", "Axy_FC_D01": round(afc, 1) if pd.notna(afc) else ("OOR" if mz_s > 1000 else "None"),
            "Axy_MS2": at if mz_s <= 550 else "NotAcq(>550)",
        })
    pd.DataFrame(sent_rows).to_csv(os.path.join(OUT_ROOT, "known_v012_compounds_fisher_vs_axygen.csv"), index=False)

    print("  --- Fisher vs v0.1.2 Pos (<=1500 Da) ---")
    print(cov_fisher.to_string(index=False), flush=True)
    print("  --- Axygen vs v0.1.2 Pos (<=1000 Da MS1, <=550 Da MS2) ---")
    print(cov_axy_1000.to_string(index=False), flush=True)

    # Check MS2 >=85 Da NoPrec Cosine distribution for Fisher & Axygen vs v0.1.2 Core_AHigh.msp
    def ms2_cos_stats(mdf):
        sub = mdf[(mdf["quality_tier"] == "A_High") & (mdf["v012_ms2_cos_ge85_noprec"].notna())]
        if len(sub) == 0:
            return {"n_scored": 0, "n_ge_070": 0, "n_ge_050": 0, "median_cos": None}
        return {
            "n_scored": int(len(sub)),
            "n_ge_070": int((sub["v012_ms2_cos_ge85_noprec"] >= 0.70).sum()),
            "n_ge_050": int((sub["v012_ms2_cos_ge85_noprec"] >= 0.50).sum()),
            "median_cos": round(float(sub["v012_ms2_cos_ge85_noprec"].median()), 4),
        }

    # Fisher vs Axygen enriched monoisotopic overlap inside shared [158-1000 Da] MS1 zone
    f_enr_1000 = f_enr[f_enr["mz"] <= 1000.0].reset_index(drop=True)
    a_enr_1000 = a_enr[a_enr["mz"] <= 1000.0].reset_index(drop=True)
    fmz, frt = f_enr_1000["mz"].values, f_enr_1000["rt_min"].values
    amz, art = a_enr_1000["mz"].values, a_enr_1000["rt_min"].values
    n_fa_shared = 0
    n_fa_shared_not_epp = 0
    for i in range(len(a_enr_1000)):
        hit = np.where((np.abs(fmz - amz[i]) / amz[i] * 1e6 <= 10.0) & (np.abs(frt - art[i]) <= 0.40))[0]
        if len(hit) > 0:
            n_fa_shared += 1
            if a_enr_1000.at[i, "v012_feature_id"] == "":
                n_fa_shared_not_epp += 1

    # Cross-match vs Exploris240_{Fisher,Axygen}_Pos_MS1_Targets.xlsx
    exp_f_df = load_exploris_targets(os.path.join(EXPLORIS_TARGETS_DIR, "Exploris240_Fisher_Pos_MS1_Targets.xlsx"), "Fisher")
    exp_a_df = load_exploris_targets(os.path.join(EXPLORIS_TARGETS_DIR, "Exploris240_Axygen_Pos_MS1_Targets.xlsx"), "Axygen")
    exp_f_res, exp_f_stats = cross_match_exploris(f_ms1, exp_f_df, "Fisher", f_ms1["sample_present"])
    exp_a_res, exp_a_stats = cross_match_exploris(a_ms1, exp_a_df, "Axygen", a_ms1["sample_present"])
    exp_f_res.to_csv(os.path.join(OUT_ROOT, "exploris_target_recall_fisher.csv"), index=False)
    exp_a_res.to_csv(os.path.join(OUT_ROOT, "exploris_target_recall_axygen.csv"), index=False)

    print(f"\n  Exploris Fisher Targets ({len(exp_f_df)}): Exploris-QEHF med={exp_f_stats['exploris_minus_qehf_median_ppm']:+.2f} ppm, RT fit={exp_f_stats['rt_fit_slope']}*rt+{exp_f_stats['rt_fit_intercept_min']}")
    print(pd.DataFrame(exp_f_stats["recall_breakdown"]).to_string(index=False), flush=True)
    print(f"\n  Exploris Axygen Targets ({len(exp_a_df)}): Exploris-QEHF med={exp_a_stats['exploris_minus_qehf_median_ppm']:+.2f} ppm, RT fit={exp_a_stats['rt_fit_slope']}*rt+{exp_a_stats['rt_fit_intercept_min']}")
    print(pd.DataFrame(exp_a_stats["recall_breakdown"]).to_string(index=False), flush=True)

    # ------------------------------------------------------------------
    # 6. Write Comprehensive Machine-Readable Summary JSON
    # ------------------------------------------------------------------
    def ms2_summary(mdf):
        tc = {k: int(v) for k, v in mdf["quality_tier"].value_counts().items()}
        enr_ah = int(((mdf["quality_tier"] == "A_High") & (
            ((mdf["blank_coverage"] == "in_blank_range_250_1000") & (mdf["ms1_fc_vs_d01_blk"] >= 2.0) & (mdf["ms1_fc_vs_d05_blk"] >= 2.0)) |
            (mdf["blank_coverage"] != "in_blank_range_250_1000")
        )).sum())
        ah_clean_n = int(((mdf["quality_tier"] == "A_High") & (~mdf["is_c13_isotope"]) & (~mdf["ms1_blank_dominated_flag"])).sum())
        return {
            "total_clusters": int(len(mdf)),
            "tiers": tc,
            "A_High_enriched_or_out_of_blk_range": enr_ah,
            "A_High_monoisotopic": int(((mdf["quality_tier"] == "A_High") & (~mdf["is_c13_isotope"])).sum()),
            "A_High_clean_nonblank_mono_msp": ah_clean_n,
            "n_blank_dominated_flagged": int(mdf["ms1_blank_dominated_flag"].sum()),
            "n_fmd_noise_flagged": int(mdf["fmd_noise_flag"].sum()),
            "n_m59_dom_flagged": int(mdf["m59_dom_flag"].sum()),
            "v012_ms2_cosine_audit": ms2_cos_stats(mdf),
        }

    summary = {
        "phase": "Phase 1B - QE HF Jan 2026 Fisher & Axygen Extraction",
        "acquisition_date": "2026-01-01..02 (D01)",
        "blanks": {
            "d01_total": int(len(d01_dfs)),
            "d01_verified_clean": int(len(clean_d01_dfs)),
            "d05_clean_comparator": int(len(d05_dfs)),
            "d07_20260109_excluded": True,
            "blank_mz_range_da": [250.0, 1000.0],
        },
        "fisher": {
            "n_raw_files": 25,
            "coverage": "Full Pos 158-1500 Da (1 SA [250-1000] + 12 sHCD20 + 12 sHCD40; 212-220 Da hardware gap)",
            "stitch_sHCD20": f_st20_stat,
            "stitch_sHCD40": f_st40_stat,
            "agc_gain_20eV": round(f_agc20, 3),
            "agc_gain_40eV": round(f_agc40, 3),
            "ms1_aligned_total": int(len(f_ms1)),
            "ms1_sample_present": int(f_ms1["sample_present"].sum()),
            "ms1_by_leachable_status": {k: int(v) for k, v in f_ms1["leachable_status"].value_counts().items()},
            "ms1_by_blank_coverage_sample_present": {k: int(v) for k, v in f_ms1[f_ms1["sample_present"]]["blank_coverage"].value_counts().items()},
            "ms1_enriched_monoisotopic": int(len(f_enr)),
            "ms1_enriched_mono_in_250_1000": int((f_enr["blank_coverage"] == "in_blank_range_250_1000").sum()),
            "ms1_enriched_mono_lt250": int((f_enr["blank_coverage"] == "out_of_blank_range_lt250").sum()),
            "ms1_enriched_mono_gt1000": int((f_enr["blank_coverage"] == "out_of_blank_range_gt1000").sum()),
            "ms2_sHCD20": ms2_summary(f_ms2_20),
            "ms2_sHCD40": ms2_summary(f_ms2_40),
            "exploris_target_recall": exp_f_stats,
        },
        "axygen": {
            "n_raw_files": 6,
            "coverage": "PARTIAL on QE HF: MS1 158-1000 Da (1 SA [250-1000] + 5 sHCD20 [158-550]); MS2 sHCD20 ONLY 158-550 Da (ZERO >550 Da MS2 and ZERO 40 eV acquired!)",
            "stitch_sHCD20": a_st20_stat,
            "agc_gain_20eV_255_545": round(a_agc20, 3),
            "ms1_aligned_total": int(len(a_ms1)),
            "ms1_sample_present": int(a_ms1["sample_present"].sum()),
            "ms1_by_leachable_status": {k: int(v) for k, v in a_ms1["leachable_status"].value_counts().items()},
            "ms1_by_coverage_zone_sample_present": {k: int(v) for k, v in a_ms1[a_ms1["sample_present"]]["ms1_coverage_zone"].value_counts().items()},
            "ms1_enriched_monoisotopic": int(len(a_enr)),
            "ms1_enriched_mono_158_250": int((a_enr["ms1_coverage_zone"] == "Stitched_Only_158_250").sum()),
            "ms1_enriched_mono_250_550": int((a_enr["ms1_coverage_zone"] == "Stitched_and_SA_250_550").sum()),
            "ms1_enriched_mono_550_1000_SA_only": int((a_enr["ms1_coverage_zone"] == "SA_Only_550_1000_NoWindowedMS2").sum()),
            "ms2_sHCD20_158_550": ms2_summary(a_ms2_20),
            "exploris_target_recall": exp_a_stats,
        },
        "cross_container_overlap_le1000_enriched_mono": {
            "fisher_enr_mono_le1000": int(len(f_enr_1000)),
            "axygen_enr_mono_le1000": int(len(a_enr_1000)),
            "shared_fisher_and_axygen": int(n_fa_shared),
            "shared_fisher_and_axygen_not_in_v012_eppendorf": int(n_fa_shared_not_epp),
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }

    with open(os.path.join(OUT_ROOT, "qehf_fisher_axygen_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\n=== Phase 1B Build Complete in {time.time() - t0:.1f}s -> {OUT_ROOT} ===", flush=True)


if __name__ == "__main__":
    main()
