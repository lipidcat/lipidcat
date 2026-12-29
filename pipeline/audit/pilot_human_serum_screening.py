"""
Pilot B: Human Serum Small-Sample Lipidomics Screening Validation against Lipid CAT v0.1.2
==========================================================================================
Directly reads Bruker maXis II .d files via BafReader (no msconvert), aligns MS1 features
using the exact PyOpenMS FeatureFindingMetabo + FeatureGroupingAlgorithmKD pipeline used
for Bruker Eppendorf exploration, derives an independent column RT shift calibration from
same-column ColCarlos-Dingyu25m SPLASH standards, and screens HumanSerum (4 Pos + 4 Neg)
against Lipid CAT v0.1.2 under frozen rules.

Outputs written under:
  processed_data\exploration\03_pilot_feasibility\serum_pilot\
"""
import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))

import os
import sys
import json
import time
import glob
import math
import numpy as np
import pandas as pd
import pyopenms as oms

sys.path.insert(0, str(_REPO_ROOT / "pipeline/readers"))
from baf_reader import BafReader

# ==============================================================================
# FROZEN CONFIGURATION & PATHS
# ==============================================================================
RAW_STD_DIR = str(_REPO_ROOT / "raw_data/RT_and_Lipid_Standards/Bruker_maXisII")
RAW_BLK_DIR = str(_REPO_ROOT / "raw_data/Blanks/Bruker_maXisII")
RAW_EPP_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Bruker_maXisII")
REF_DB_DIR = str(_REPO_ROOT / "ref_db")
BRUKER_POS_REF = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet")
QEHF_POS_REF = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full/qehf_pos_aligned_ms1.parquet")
QEHF_NEG_REF = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full/qehf_neg_aligned_ms1.parquet")

OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/03_pilot_feasibility/serum_pilot")
CACHE_DIR = os.path.join(OUT_DIR, "cache")
os.makedirs(CACHE_DIR, exist_ok=True)

# Frozen screening parameters (defined before execution)
PRIMARY_PPM_TOL = 10.0
SENSITIVITY_PPM_TOL = 15.0
RT_TOL_MIN = 0.35
MIN_REPS_PRIMARY = 3  # >=3/4 replicates
EIC_SNR_MIN_INT = 500.0  # minimum apex count to call EIC peak detected

# Target HumanSerum cohort (ColCarlos-Dingyu25m, 2026-02-22)
POS_SERUM_FILES = sorted(glob.glob(os.path.join(
    RAW_STD_DIR, "Pos_HumanSerum_MS1_Full_ColCarlos-Dingyu25m_Rep*_20260222*.d"
)))
NEG_SERUM_FILES = sorted(glob.glob(os.path.join(
    RAW_STD_DIR, "Neg_HumanSerum_MS1_Full_ColCarlos-Dingyu25m_Rep*_20260222*.d"
)))

# Independent same-column SPLASH RT calibration standards (ColCarlos-Dingyu25m, 2026-02-21)
POS_SPLASH_FILES = sorted(glob.glob(os.path.join(
    RAW_STD_DIR, "Pos_SPLASH_MS1_Full_ColCarlos-Dingyu25m_Rep*_20260221*.d"
)))

# Same-instrument Bruker reference blanks & empty Eppendorf tube runs (for direct EIC apex ratios)
BRUKER_POS_BLKS = [
    os.path.join(RAW_BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_Blk01_20241027-ID60524.d"),
    os.path.join(RAW_BLK_DIR, "Pos_Blank-Solvent_MS1_Full_FullRange_Blk02_20241027-ID60531.d"),
]
BRUKER_POS_TUBES = [
    os.path.join(RAW_EPP_DIR, "Pos_Eppendorf-E27n30-BX_MS1_Full_FullRange_Rep01_20241027-ID60525.d"),
]
BRUKER_NEG_BLKS = [
    os.path.join(RAW_BLK_DIR, "Neg_Blank-Solvent_MS1_Full_FullRange_Blk07_20241023-ID60477.d"),
]
BRUKER_NEG_TUBES = [
    os.path.join(RAW_EPP_DIR, "Neg_Eppendorf-E2027-BX_MS2_CID40-YA23_FullRange_Rep01_20241023-ID60478.d"),
    os.path.join(RAW_EPP_DIR, "Neg_Eppendorf-E2027-BX_MS2_CID20-YA23_FullRange_Rep01_20241023-ID60481.d"),
]

# 9 SPLASH deuterated lipid standards from Paper Table S20 (Dionex reference RTs)
SPLASH_ANCHORS = [
    ("LPC_18:1_d7",    529.3994,  4.85),
    ("MG_18:1_d7",     364.3429,  5.91),
    ("PI_15:0-18:1_d7",847.6036, 10.86),
    ("PG_15:0-18:1_d7",759.5875, 11.17),
    ("SM_18:1_d9",     738.6470, 11.92),
    ("PC_15:0-18:1_d7",753.6134, 12.75),
    ("DG_15:0-18:1_d7",605.5844, 15.78),
    ("TG_15:0-18:1_d7",829.7985, 21.24),
    ("CE_18:1_d7",     675.6779, 22.08),
]


# ==============================================================================
# HELPER FUNCTIONS: BAF READING, FEATURE FINDING, DIRECT EIC EXTRACTION
# ==============================================================================
def load_baf_ms1_scans(d_path, rt_min_s=12.0, rt_max_s=1500.0, min_int=200.0):
    """Read centroided MS1 scans directly from Bruker .d via BafReader."""
    scans = []
    n_ms1 = 0
    n_ms2 = 0
    rt_lo, rt_hi = 1e9, 0.0
    with BafReader(d_path, raw_calibration=False) as r:
        rows, _ = r.get_spectra_table()
        for sid, rt_s, ak, parent, lmz, lint, pmz, pint in rows:
            if rt_s < rt_lo:
                rt_lo = rt_s
            if rt_s > rt_hi:
                rt_hi = rt_s
            if ak == 1:
                n_ms1 += 1
                if rt_min_s <= rt_s <= rt_max_s:
                    m = r.read_double(lmz)
                    i = r.read_float(lint)
                    if len(m) > 0:
                        if min_int > 0:
                            mask = i >= min_int
                            m = m[mask]
                            i = i[mask]
                        scans.append((float(rt_s), m, i))
            elif ak == 2:
                n_ms2 += 1
    meta = {
        "file": os.path.basename(d_path),
        "n_ms1_total": n_ms1,
        "n_ms2_total": n_ms2,
        "n_ms1_in_window": len(scans),
        "rt_min_min": round(rt_lo / 60.0, 3) if rt_lo < 1e8 else 0.0,
        "rt_max_min": round(rt_hi / 60.0, 3),
    }
    return scans, meta


def find_features_from_baf(d_path, cache_prefix):
    """Extract PyOpenMS MS1 features directly from BafReader scans (cached)."""
    bn = os.path.basename(d_path).replace(".d", "")
    cache_pq = os.path.join(CACHE_DIR, f"{cache_prefix}_{bn}_fmap.parquet")
    cache_meta = os.path.join(CACHE_DIR, f"{cache_prefix}_{bn}_meta.json")
    if os.path.exists(cache_pq) and os.path.exists(cache_meta):
        df = pd.read_parquet(cache_pq)
        with open(cache_meta, "r", encoding="utf-8") as fh:
            meta = json.load(fh)
        fmap = oms.FeatureMap()
        for mz, rt_s, inten, ch in zip(df["mz"], df["rt_s"], df["intensity"], df["charge"]):
            f = oms.Feature()
            f.setMZ(float(mz))
            f.setRT(float(rt_s))
            f.setIntensity(float(inten))
            f.setCharge(int(ch))
            fmap.push_back(f)
        fmap.setUniqueIds()
        return fmap, meta

    t0 = time.time()
    scans, meta = load_baf_ms1_scans(d_path, rt_min_s=12.0, rt_max_s=1500.0, min_int=200.0)
    exp = oms.MSExperiment()
    for rt_s, m, i in scans:
        spec = oms.MSSpectrum()
        spec.setMSLevel(1)
        spec.setRT(rt_s)
        spec.set_peaks((m, i))
        exp.addSpectrum(spec)
    exp.updateRanges()

    mtd = oms.MassTraceDetection()
    p = mtd.getDefaults()
    p.setValue("mass_error_ppm", 15.0)
    p.setValue("noise_threshold_int", 400.0)
    p.setValue("chrom_peak_snr", 3.0)
    p.setValue("min_trace_length", 3.0)
    mtd.setParameters(p)
    traces = []
    mtd.run(exp, traces, 0)

    epd = oms.ElutionPeakDetection()
    pe = epd.getDefaults()
    pe.setValue("width_filtering", "fixed")
    pe.setValue("min_fwhm", 2.0)
    pe.setValue("max_fwhm", 60.0)
    epd.setParameters(pe)
    epd_traces = []
    epd.detectPeaks(traces, epd_traces)

    ffm = oms.FeatureFindingMetabo()
    pf = ffm.getDefaults()
    pf.setValue("isotope_filtering_model", "none")
    pf.setValue("remove_single_traces", "false")
    pf.setValue("charge_lower_bound", 1)
    pf.setValue("charge_upper_bound", 2)
    pf.setValue("report_convex_hulls", "false")
    ffm.setParameters(pf)
    fmap = oms.FeatureMap()
    chroms = []
    ffm.run(epd_traces, fmap, chroms)
    fmap.setUniqueIds()

    rows = [(f.getMZ(), f.getRT(), f.getIntensity(), f.getCharge()) for f in fmap]
    df = pd.DataFrame(rows, columns=["mz", "rt_s", "intensity", "charge"])
    df.to_parquet(cache_pq, index=False)
    meta["n_features"] = int(fmap.size())
    meta["extract_sec"] = round(time.time() - t0, 2)
    with open(cache_meta, "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)
    return fmap, meta


def align_replicates(fmaps, file_labels, prefix):
    """Link 4 replicate FeatureMaps via FeatureGroupingAlgorithmKD (same params as Bruker step2)."""
    linker = oms.FeatureGroupingAlgorithmKD()
    lp = linker.getDefaults()
    lp.setValue("mz_unit", "ppm")
    lp.setValue("warp:enabled", "true")
    lp.setValue("warp:rt_tol", 45.0)
    lp.setValue("warp:mz_tol", 15.0)
    lp.setValue("link:mz_tol", 15.0)
    lp.setValue("link:rt_tol", 25.0)
    lp.setValue("link:charge_merging", "With_charge_zero")
    linker.setParameters(lp)

    cmap = oms.ConsensusMap()
    linker.group(fmaps, cmap)

    rows = []
    n_files = len(fmaps)
    for idx, cf in enumerate(cmap):
        handles = cf.getFeatureList()
        ints = [0.0] * n_files
        mzs = []
        rts = []
        for h in handles:
            mi = h.getMapIndex()
            ints[mi] = max(ints[mi], float(h.getIntensity()))
            mzs.append(float(h.getMZ()))
            rts.append(float(h.getRT()) / 60.0)
        nz = [x for x in ints if x > 0]
        mean_mz = float(cf.getMZ())
        mean_rt = float(cf.getRT()) / 60.0
        mz_sd_ppm = float(np.std(mzs) / mean_mz * 1e6) if len(mzs) > 1 else 0.0
        rt_sd_min = float(np.std(rts)) if len(rts) > 1 else 0.0
        rec = {
            "serum_feature_id": f"{prefix}_{idx+1:05d}",
            "mz": mean_mz,
            "rt_min": mean_rt,
            "charge": int(cf.getCharge()),
            "n_reps": int(len(nz)),
            "mz_sd_ppm": round(mz_sd_ppm, 3),
            "rt_sd_min": round(rt_sd_min, 4),
            "intensity_mean_all4": float(np.mean(ints)),
            "intensity_mean_detected": float(np.mean(nz)) if nz else 0.0,
            "intensity_median_all4": float(np.median(ints)),
            "intensity_max": float(np.max(ints)),
            "intensity_cv_detected": round(float(np.std(nz) / np.mean(nz)), 4) if len(nz) > 1 and np.mean(nz) > 0 else 0.0,
        }
        for fi, lbl in enumerate(file_labels):
            rec[f"int_{lbl}"] = ints[fi]
        rows.append(rec)
    return pd.DataFrame(rows)


def extract_eic_batch(d_path, targets_df, ppm_tol=15.0, rt_tol_min=0.45):
    """
    Scan a single Bruker .d file ONCE and extract EIC apex intensity, apex RT, apex m/z,
    and n_scans_above_500 for every target row in targets_df (expects target_mz, target_rt_min).
    100% scan-rate invariant (apex height in Bruker counts).
    """
    n_t = len(targets_df)
    t_mz = targets_df["target_mz"].to_numpy(dtype=np.float64)
    t_rt = targets_df["target_rt_min"].to_numpy(dtype=np.float64)
    mz_lo = t_mz * (1.0 - ppm_tol * 1e-6)
    mz_hi = t_mz * (1.0 + ppm_tol * 1e-6)
    rt_lo = (t_rt - rt_tol_min) * 60.0
    rt_hi = (t_rt + rt_tol_min) * 60.0

    best_int = np.zeros(n_t, dtype=np.float64)
    best_rt = np.full(n_t, np.nan, dtype=np.float64)
    best_mz = np.full(n_t, np.nan, dtype=np.float64)
    n_hits = np.zeros(n_t, dtype=np.int32)

    scans, _ = load_baf_ms1_scans(d_path, rt_min_s=12.0, rt_max_s=1500.0, min_int=0.0)
    for rt_s, m, inten in scans:
        if len(m) == 0:
            continue
        active = np.where((rt_s >= rt_lo) & (rt_s <= rt_hi))[0]
        if len(active) == 0:
            continue
        for idx in active:
            lo_i = np.searchsorted(m, mz_lo[idx], side="left")
            hi_i = np.searchsorted(m, mz_hi[idx], side="right")
            if hi_i > lo_i:
                sub_i = inten[lo_i:hi_i]
                k = int(np.argmax(sub_i))
                val = float(sub_i[k])
                if val >= EIC_SNR_MIN_INT:
                    n_hits[idx] += 1
                if val > best_int[idx]:
                    best_int[idx] = val
                    best_rt[idx] = rt_s / 60.0
                    best_mz[idx] = float(m[lo_i + k])

    return pd.DataFrame({
        "apex_int": best_int,
        "apex_rt_min": best_rt,
        "apex_mz": best_mz,
        "apex_ppm": (best_mz - t_mz) / t_mz * 1e6,
        "n_scans_ge500": n_hits,
    })


def fit_rt_calibration(anchor_df):
    """
    Build a piecewise-linear monotonic RT calibration curve:
      dionex_rt -> colcarlos_rt (and inverse colcarlos_rt -> dionex_rt_cal).
    Uses linear extrapolation outside anchor endpoints.
    """
    a = anchor_df.dropna(subset=["ref_rt_dionex_min", "obs_rt_colcarlos_min"]).sort_values("ref_rt_dionex_min")
    x = a["ref_rt_dionex_min"].to_numpy(dtype=np.float64)
    y = a["obs_rt_colcarlos_min"].to_numpy(dtype=np.float64)
    # Check monotonicity of y
    assert np.all(np.diff(y) > 0), f"Non-monotonic SPLASH RTs: {y}"

    def dionex_to_colcarlos(rt_arr):
        rt_arr = np.asarray(rt_arr, dtype=np.float64)
        out = np.interp(rt_arr, x, y)
        # Linear extrapolation below x[0] and above x[-1]
        s_lo = (y[1] - y[0]) / (x[1] - x[0])
        s_hi = (y[-1] - y[-2]) / (x[-1] - x[-2])
        lo_m = rt_arr < x[0]
        hi_m = rt_arr > x[-1]
        out[lo_m] = y[0] + s_lo * (rt_arr[lo_m] - x[0])
        out[hi_m] = y[-1] + s_hi * (rt_arr[hi_m] - x[-1])
        return out

    def colcarlos_to_dionex(rt_arr):
        rt_arr = np.asarray(rt_arr, dtype=np.float64)
        out = np.interp(rt_arr, y, x)
        s_lo = (x[1] - x[0]) / (y[1] - y[0])
        s_hi = (x[-1] - x[-2]) / (y[-1] - y[-2])
        lo_m = rt_arr < y[0]
        hi_m = rt_arr > y[-1]
        out[lo_m] = x[0] + s_lo * (rt_arr[lo_m] - y[0])
        out[hi_m] = x[-1] + s_hi * (rt_arr[hi_m] - y[-1])
        return out

    return dionex_to_colcarlos, colcarlos_to_dionex


def match_serum_to_v012(serum_df, v012_pol_df, ppm_tol, rt_tol, rt_col_serum, min_reps=3):
    """
    Screen aligned serum features against v0.1.2 features for one polarity.
    Returns matched DataFrame (at most 1 best serum feature per v0.1.2 feature, plus
    n_candidates_in_window so collisions are transparent).
    """
    sub_s = serum_df[serum_df["n_reps"] >= min_reps].reset_index(drop=True)
    s_mz = sub_s["mz"].to_numpy(dtype=np.float64)
    s_rt = sub_s[rt_col_serum].to_numpy(dtype=np.float64)
    s_int = sub_s["intensity_mean_all4"].to_numpy(dtype=np.float64)

    rows = []
    for _, v in v012_pol_df.iterrows():
        vmz = float(v["canonical_mz"])
        vrt = float(v["canonical_rt_dionex_min"])
        ppm = (s_mz - vmz) / vmz * 1e6
        drt = s_rt - vrt
        mask = (np.abs(ppm) <= ppm_tol) & (np.abs(drt) <= rt_tol)
        if not np.any(mask):
            continue
        idxs = np.where(mask)[0]
        # Normalized combined distance
        dist = np.sqrt((ppm[idxs] / ppm_tol) ** 2 + (drt[idxs] / rt_tol) ** 2)
        best_k = idxs[int(np.argmin(dist))]
        sf = sub_s.iloc[best_k]
        rows.append({
            "feature_id": v["feature_id"],
            "compound_id": v["compound_id"],
            "polarity": v["polarity"],
            "paper_id": v["paper_id"],
            "structural_name": v["structural_name"],
            "chemical_class": v["chemical_class"],
            "adduct": v["adduct"],
            "library_role": v["library_role"],
            "candidate_substatus": v["candidate_substatus"],
            "recommended_action": v["recommended_action"],
            "is_endogenous_lipid_mimic": bool(v["is_endogenous_lipid_mimic"]),
            "n_platforms_detected": int(v["n_platforms_detected"]),
            "v012_mz": vmz,
            "v012_rt_dionex_min": vrt,
            "v012_rt_bruker_min": float(v["rt_bruker_min"]) if pd.notna(v["rt_bruker_min"]) else np.nan,
            "serum_feature_id": sf["serum_feature_id"],
            "serum_mz": float(sf["mz"]),
            "serum_rt_raw_min": float(sf["rt_min"]),
            "serum_rt_cal_min": float(sf["rt_cal_dionex_min"]),
            "ppm_err": round(float(ppm[best_k]), 3),
            "drt_used_min": round(float(drt[best_k]), 4),
            "serum_n_reps": int(sf["n_reps"]),
            "serum_area_mean_all4": float(sf["intensity_mean_all4"]),
            "serum_area_max": float(sf["intensity_max"]),
            "serum_area_cv": float(sf["intensity_cv_detected"]),
            "n_serum_candidates_in_window": int(len(idxs)),
        })
    return pd.DataFrame(rows)


def main():
    t_start = time.time()
    print("=== Pilot B: Human Serum Screening Validation against Lipid CAT v0.1.2 ===", flush=True)
    assert len(POS_SERUM_FILES) == 4, f"Expected 4 Pos serum files, got {len(POS_SERUM_FILES)}"
    assert len(NEG_SERUM_FILES) == 4, f"Expected 4 Neg serum files, got {len(NEG_SERUM_FILES)}"
    assert len(POS_SPLASH_FILES) == 2, f"Expected 2 Pos SPLASH files, got {len(POS_SPLASH_FILES)}"

    # ------------------------------------------------------------------
    # 1. Load Lipid CAT v0.1.2 tables
    # ------------------------------------------------------------------
    cmp_df = pd.read_parquet(os.path.join(REF_DB_DIR, "tables", "compounds.parquet"))
    feat_df = pd.read_parquet(os.path.join(REF_DB_DIR, "tables", "features.parquet"))
    quar_df = pd.read_parquet(os.path.join(REF_DB_DIR, "tables", "quarantine_artifacts.parquet"))
    ghost_df = quar_df[quar_df["artifact_type"] == "bruker_qtof_ringing_ghost"].copy().reset_index(drop=True)

    v012 = feat_df.merge(
        cmp_df[["compound_id", "structural_name", "chemical_class", "annotation_level"]],
        on="compound_id",
        how="left",
    )
    assert len(v012) == len(feat_df) and len(v012) > 0
    assert len(ghost_df) == 11

    # ------------------------------------------------------------------
    # 2. Extract & align MS1 features for Pos & Neg HumanSerum (4 reps each)
    # ------------------------------------------------------------------
    print("\n[Step 1] Extracting & aligning Pos HumanSerum (n=4) via BafReader + PyOpenMS...", flush=True)
    pos_fmaps, pos_metas = [], []
    for p in POS_SERUM_FILES:
        fm, meta = find_features_from_baf(p, "serum_pos")
        pos_fmaps.append(fm)
        pos_metas.append(meta)
        print(f"  {meta['file']} | MS1={meta['n_ms1_total']}, MS2={meta['n_ms2_total']}, feat={meta['n_features']}", flush=True)
    pos_aligned = align_replicates(pos_fmaps, [f"Rep0{i+1}" for i in range(4)], "SER_POS")
    print(f"  Aligned Pos HumanSerum features: total={len(pos_aligned)}, >=3/4={int((pos_aligned['n_reps']>=3).sum())}, 4/4={int((pos_aligned['n_reps']==4).sum())}", flush=True)

    print("\n[Step 2] Extracting & aligning Neg HumanSerum (n=4) via BafReader + PyOpenMS...", flush=True)
    neg_fmaps, neg_metas = [], []
    for p in NEG_SERUM_FILES:
        fm, meta = find_features_from_baf(p, "serum_neg")
        neg_fmaps.append(fm)
        neg_metas.append(meta)
        print(f"  {meta['file']} | MS1={meta['n_ms1_total']}, MS2={meta['n_ms2_total']}, feat={meta['n_features']}", flush=True)
    neg_aligned = align_replicates(neg_fmaps, [f"Rep0{i+1}" for i in range(4)], "SER_NEG")
    print(f"  Aligned Neg HumanSerum features: total={len(neg_aligned)}, >=3/4={int((neg_aligned['n_reps']>=3).sum())}, 4/4={int((neg_aligned['n_reps']==4).sum())}", flush=True)

    # ------------------------------------------------------------------
    # 3. Independent Column RT Calibration from ColCarlos-Dingyu25m SPLASH
    # ------------------------------------------------------------------
    print("\n[Step 3] Measuring ColCarlos-Dingyu25m RT shift from same-column SPLASH standards...", flush=True)
    splash_targets = pd.DataFrame([
        {"anchor_name": nm, "target_mz": mz, "ref_rt_dionex_min": rt, "target_rt_min": rt}
        for nm, mz, rt in SPLASH_ANCHORS
    ])
    sp_runs = []
    for p in POS_SPLASH_FILES:
        # Full 0.2-25.0 min search window so large column RT shifts (-1.3 to -6.4 min) are never truncated
        eic = extract_eic_batch(p, splash_targets, ppm_tol=20.0, rt_tol_min=10.0)
        sp_runs.append(eic)

    cal_rows = []
    for i, row in splash_targets.iterrows():
        rts = [r.loc[i, "apex_rt_min"] for r in sp_runs if r.loc[i, "apex_int"] >= 1000.0]
        ppms = [r.loc[i, "apex_ppm"] for r in sp_runs if r.loc[i, "apex_int"] >= 1000.0]
        ints = [r.loc[i, "apex_int"] for r in sp_runs]
        obs_rt = float(np.mean(rts)) if rts else np.nan
        shift = obs_rt - float(row["ref_rt_dionex_min"]) if pd.notna(obs_rt) else np.nan
        cal_rows.append({
            "anchor_name": row["anchor_name"],
            "anchor_type": "SPLASH_deuterated_standard",
            "mz": row["target_mz"],
            "ref_rt_dionex_min": row["ref_rt_dionex_min"],
            "obs_rt_colcarlos_min": round(obs_rt, 4) if pd.notna(obs_rt) else np.nan,
            "rt_shift_colcarlos_minus_dionex_min": round(shift, 4) if pd.notna(shift) else np.nan,
            "mean_ppm_err": round(float(np.mean(ppms)), 2) if ppms else np.nan,
            "mean_apex_int": round(float(np.mean(ints)), 1),
            "n_reps_detected": len(rts),
        })
    splash_cal_df = pd.DataFrame(cal_rows)
    print(splash_cal_df[["anchor_name", "ref_rt_dionex_min", "obs_rt_colcarlos_min", "rt_shift_colcarlos_minus_dionex_min", "mean_ppm_err", "mean_apex_int"]].to_string(index=False), flush=True)

    dionex_to_col, col_to_dionex = fit_rt_calibration(splash_cal_df)
    pos_aligned["rt_cal_dionex_min"] = col_to_dionex(pos_aligned["rt_min"].to_numpy())
    neg_aligned["rt_cal_dionex_min"] = col_to_dionex(neg_aligned["rt_min"].to_numpy())

    # Save aligned serum feature tables
    pos_aligned.to_parquet(os.path.join(OUT_DIR, "serum_pos_aligned_ms1.parquet"), index=False)
    neg_aligned.to_parquet(os.path.join(OUT_DIR, "serum_neg_aligned_ms1.parquet"), index=False)

    # Cross-check SPLASH calibration curve on independent HumanSerum endogenous FA & contaminant anchors
    val_anchors = [
        ("FA 14:0 [M-H]-", "Neg", 227.20218, 5.011),
        ("FA 18:2 [M-H]-", "Neg", 279.23350, 5.521),
        ("FA 16:0 [M-H]-", "Neg", 255.23332, 6.286),
        ("FA 18:1 [M-H]-", "Neg", 281.24860, 6.445),
        ("FA 18:0 [M-H]-", "Neg", 283.26469, 7.754),
        ("FA 20:0 [M-H]-", "Neg", 311.29617, 9.512),
        ("FA 22:0 [M-H]-", "Neg", 339.32750, 11.347),
        ("Oleamide [M+H]+", "Pos", 282.27912, 5.712),
        ("Erucamide [M+H]+", "Pos", 338.34174, 8.340),
        ("Alcanox 240 [M+H]+", "Pos", 663.45370, 13.809),
        ("Alcanox 240 [M+NH4]+", "Pos", 680.48022, 13.809),
        ("Irgafos 168 [M+H]+", "Pos", 647.45922, 17.835),
    ]
    val_rows = []
    for nm, pol, tmz, ref_rt in val_anchors:
        sdf = pos_aligned if pol == "Pos" else neg_aligned
        sub = sdf[sdf["n_reps"] >= 3]
        ppm = (sub["mz"] - tmz) / tmz * 1e6
        drt_raw = sub["rt_min"] - ref_rt
        drt_cal = sub["rt_cal_dionex_min"] - ref_rt
        m = (np.abs(ppm) <= 15.0) & (np.abs(drt_cal) <= 1.2)
        if np.any(m):
            cand = sub[m].copy()
            cand["abs_drt_cal"] = np.abs(drt_cal[m])
            best = cand.sort_values(["abs_drt_cal", "intensity_mean_all4"], ascending=[True, False]).iloc[0]
            obs_rt = float(best["rt_min"])
            cal_rt = float(best["rt_cal_dionex_min"])
            val_rows.append({
                "anchor_name": nm,
                "anchor_type": f"HumanSerum_independent_check_{pol}",
                "mz": tmz,
                "ref_rt_dionex_min": ref_rt,
                "obs_rt_colcarlos_min": round(obs_rt, 4),
                "rt_shift_colcarlos_minus_dionex_min": round(obs_rt - ref_rt, 4),
                "cal_rt_dionex_min": round(cal_rt, 4),
                "residual_after_splash_cal_min": round(cal_rt - ref_rt, 4),
                "mean_ppm_err": round((float(best["mz"]) - tmz) / tmz * 1e6, 2),
                "mean_apex_int": round(float(best["intensity_mean_all4"]), 1),
                "n_reps_detected": int(best["n_reps"]),
            })
        else:
            val_rows.append({
                "anchor_name": nm,
                "anchor_type": f"HumanSerum_independent_check_{pol}",
                "mz": tmz,
                "ref_rt_dionex_min": ref_rt,
                "obs_rt_colcarlos_min": np.nan,
                "rt_shift_colcarlos_minus_dionex_min": np.nan,
                "cal_rt_dionex_min": np.nan,
                "residual_after_splash_cal_min": np.nan,
                "mean_ppm_err": np.nan,
                "mean_apex_int": 0.0,
                "n_reps_detected": 0,
            })
    val_cal_df = pd.DataFrame(val_rows)
    splash_cal_df["cal_rt_dionex_min"] = splash_cal_df["ref_rt_dionex_min"]
    splash_cal_df["residual_after_splash_cal_min"] = 0.0
    rt_cal_all = pd.concat([splash_cal_df, val_cal_df], ignore_index=True)
    rt_cal_all.to_csv(os.path.join(OUT_DIR, "rt_shift_calibration.csv"), index=False)
    print("\n[Step 3b] Independent HumanSerum anchor RT residuals after SPLASH calibration:", flush=True)
    print(val_cal_df[["anchor_name", "ref_rt_dionex_min", "obs_rt_colcarlos_min", "rt_shift_colcarlos_minus_dionex_min", "residual_after_splash_cal_min", "mean_ppm_err"]].to_string(index=False), flush=True)

    # ------------------------------------------------------------------
    # 4. Run Frozen Screening against Lipid CAT v0.1.2
    #    Matrix: (Raw RT vs SPLASH-Calibrated RT) x (10 ppm vs 15 ppm) x (>=3/4, 4/4, >=1/4)
    # ------------------------------------------------------------------
    print("\n[Step 4] Running frozen v0.1.2 screening matrix...", flush=True)
    v012_pos = v012[v012["polarity"] == "Pos"].reset_index(drop=True)
    v012_neg = v012[v012["polarity"] == "Neg"].reset_index(drop=True)

    screening_configs = [
        ("raw_rt_10ppm_ge3",  "rt_min",            10.0, 3),
        ("raw_rt_15ppm_ge3",  "rt_min",            15.0, 3),
        ("cal_rt_10ppm_ge3",  "rt_cal_dionex_min", 10.0, 3),
        ("cal_rt_15ppm_ge3",  "rt_cal_dionex_min", 15.0, 3),
        ("cal_rt_10ppm_4of4", "rt_cal_dionex_min", 10.0, 4),
        ("cal_rt_10ppm_ge1",  "rt_cal_dionex_min", 10.0, 1),
    ]
    hits_by_cfg = {}
    summary_rows = []
    for cfg_name, rt_col, ppm_tol, min_reps in screening_configs:
        hp = match_serum_to_v012(pos_aligned, v012_pos, ppm_tol, RT_TOL_MIN, rt_col, min_reps)
        hn = match_serum_to_v012(neg_aligned, v012_neg, ppm_tol, RT_TOL_MIN, rt_col, min_reps)
        h = pd.concat([hp, hn], ignore_index=True)
        hits_by_cfg[cfg_name] = h

        # Build complete stratified counts across all (library_role, recommended_action, polarity)
        for role in ["PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED", "CANDIDATE_MS1_POOL"]:
            for act in ["EXCLUDE_CONFIRMED_EXOGENOUS", "EXCLUDE_SOLVENT_BACKGROUND", "EXCLUDE_UNANNOTATED_LEACHABLE", "WARN_QUANT_INTERFERENCE"]:
                for pol in ["Pos", "Neg"]:
                    denom = int(((v012["library_role"] == role) & (v012["recommended_action"] == act) & (v012["polarity"] == pol)).sum())
                    if denom == 0:
                        continue
                    sub_h = h[(h["library_role"] == role) & (h["recommended_action"] == act) & (h["polarity"] == pol)]
                    n_hits = int(len(sub_h))
                    n_cmp = int(sub_h["compound_id"].nunique())
                    summary_rows.append({
                        "config": cfg_name,
                        "rt_mode": "Calibrated_RT" if rt_col == "rt_cal_dionex_min" else "Raw_RT",
                        "ppm_tol": ppm_tol,
                        "min_reps": min_reps,
                        "library_role": role,
                        "library_group": "PRIMARY_MS2_LIBRARY" if role.startswith("PRIMARY_MS2") else "CANDIDATE_MS1_POOL",
                        "recommended_action": act,
                        "polarity": pol,
                        "v012_n_features": denom,
                        "serum_hits_features": n_hits,
                        "hit_rate_pct": round(100.0 * n_hits / denom, 2),
                        "serum_hits_compounds": n_cmp,
                    })

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(os.path.join(OUT_DIR, "serum_screening_summary_by_role_action.csv"), index=False)

    # Save detailed hit tables for primary calibrated (10 ppm) and raw (10 ppm) and 15 ppm sensitivity
    hits_cal10 = hits_by_cfg["cal_rt_10ppm_ge3"].copy()
    hits_raw10 = hits_by_cfg["raw_rt_10ppm_ge3"].copy()
    hits_cal15 = hits_by_cfg["cal_rt_15ppm_ge3"].copy()

    # Annotate primary hits with Bruker Pos & QE HF Pos/Neg empty-tube reference fold changes
    bruker_pos = pd.read_parquet(BRUKER_POS_REF)
    qehf_pos = pd.read_parquet(QEHF_POS_REF)
    qehf_neg = pd.read_parquet(QEHF_NEG_REF)

    def attach_ref_intensities(df_hits):
        if len(df_hits) == 0:
            return df_hits
        out = df_hits.copy()
        b_blk_list, b_tube_list, b_fc_list = [], [], []
        q_blk_list, q_tube_list, q_fc_list = [], [], []
        for _, r in out.iterrows():
            vmz, vrt, pol = float(r["v012_mz"]), float(r["v012_rt_dionex_min"]), r["polarity"]
            # Bruker Pos reference (aligned_ms1_features.parquet)
            if pol == "Pos":
                ppm_b = np.abs(bruker_pos["mz"] - vmz) / vmz * 1e6
                drt_b = np.abs(bruker_pos["rt_splash_aligned_min"] - vrt)
                mb = (ppm_b <= 15.0) & (drt_b <= 0.45)
                if np.any(mb):
                    bk = bruker_pos[mb].sort_values("max_sample_mean", ascending=False).iloc[0]
                    b_blk_list.append(float(bk["Blank_20241027_mean"]))
                    b_tube_list.append(float(bk["max_sample_mean"]))
                    b_fc_list.append(float(bk["FC_E27n30_vs_Blk"]) if pd.notna(bk["FC_E27n30_vs_Blk"]) else np.nan)
                else:
                    b_blk_list.append(np.nan); b_tube_list.append(np.nan); b_fc_list.append(np.nan)
            else:
                b_blk_list.append(np.nan); b_tube_list.append(np.nan); b_fc_list.append(np.nan)

            # QE HF reference (Pos or Neg)
            qref = qehf_pos if pol == "Pos" else qehf_neg
            ppm_q = np.abs(qref["mz"] - vmz) / vmz * 1e6
            drt_q = np.abs(qref["rt_min"] - vrt)
            mq = (ppm_q <= 10.0) & (drt_q <= 0.45)
            if np.any(mq):
                qk = qref[mq].sort_values("max_batch_stitched_mean", ascending=False).iloc[0]
                q_blk_list.append(float(qk["BlkSameDay_E27_mean"]))
                q_tube_list.append(float(qk["max_batch_stitched_mean"]))
                q_fc_list.append(float(qk["max_fc_vs_blk"]) if pd.notna(qk["max_fc_vs_blk"]) else np.nan)
            else:
                q_blk_list.append(np.nan); q_tube_list.append(np.nan); q_fc_list.append(np.nan)

        out["bruker_ref_blank_area"] = b_blk_list
        out["bruker_ref_tube_area"] = b_tube_list
        out["bruker_ref_tube_vs_blk_fc"] = b_fc_list
        out["serum_vs_bruker_blank_area_ratio"] = np.where(
            out["bruker_ref_blank_area"].fillna(0) > 0,
            out["serum_area_mean_all4"] / out["bruker_ref_blank_area"],
            np.nan,
        )
        out["serum_vs_bruker_tube_area_ratio"] = np.where(
            out["bruker_ref_tube_area"].fillna(0) > 0,
            out["serum_area_mean_all4"] / out["bruker_ref_tube_area"],
            np.nan,
        )
        out["qehf_ref_blank_area"] = q_blk_list
        out["qehf_ref_tube_area"] = q_tube_list
        out["qehf_ref_tube_vs_blk_fc"] = q_fc_list
        return out

    hits_cal10 = attach_ref_intensities(hits_cal10)
    hits_raw10 = attach_ref_intensities(hits_raw10)
    hits_cal15 = attach_ref_intensities(hits_cal15)

    hits_cal10.to_csv(os.path.join(OUT_DIR, "serum_v012_screening_hits_cal10ppm.csv"), index=False)
    hits_raw10.to_csv(os.path.join(OUT_DIR, "serum_v012_screening_hits_raw10ppm.csv"), index=False)
    hits_cal15.to_csv(os.path.join(OUT_DIR, "serum_v012_screening_hits_cal15ppm.csv"), index=False)

    # Pos Serum/Tube area ratio audit (Primary MS2 vs MS1 Candidate Pool collision comparison)
    hp = hits_cal10[hits_cal10["polarity"] == "Pos"].copy()
    hp["ratio_regime"] = np.where(
        hp["serum_vs_bruker_tube_area_ratio"].isna(), "No_Bruker_Tube_Ref",
        np.where(hp["serum_vs_bruker_tube_area_ratio"] < 1.0, "Tube_Dominated_lt1x",
        np.where(hp["serum_vs_bruker_tube_area_ratio"] < 5.0, "Borderline_1to5x", "Serum_Dominated_ge5x"))
    )
    piv_ratio = hp.groupby(["library_role", "recommended_action", "ratio_regime"]).size().unstack(fill_value=0).reset_index()
    piv_ratio.to_csv(os.path.join(OUT_DIR, "serum_pos_tube_ratio_audit.csv"), index=False)

    # Print top-line screening summary
    print("\n=== Top-Line Screening Summary (Primary MS2 vs MS1 Candidate Pool) ===", flush=True)
    for cfg in ["raw_rt_10ppm_ge3", "cal_rt_10ppm_ge3", "cal_rt_15ppm_ge3", "cal_rt_10ppm_4of4", "cal_rt_10ppm_ge1"]:
        h = hits_by_cfg[cfg]
        n_tot = len(h)
        n_prim = int(h["library_role"].str.startswith("PRIMARY_MS2").sum())
        n_core = int((h["library_role"] == "PRIMARY_MS2_CORE").sum())
        n_ext = int((h["library_role"] == "PRIMARY_MS2_EXTENDED").sum())
        n_cand = int((h["library_role"] == "CANDIDATE_MS1_POOL").sum())
        n_exog = int((h["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS").sum())
        n_unan = int((h["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE").sum())
        n_warn = int((h["recommended_action"] == "WARN_QUANT_INTERFERENCE").sum())
        print(f"  {cfg:18s} | Total={n_tot:3d} (Primary={n_prim:3d} [Core={n_core:3d}, Ext={n_ext:2d}], Cand={n_cand:3d}) | Exog={n_exog:2d}, Unann={n_unan:3d}, Warn={n_warn:2d}", flush=True)

    # ------------------------------------------------------------------
    # 5. Direct EIC Apex Intensity Analysis (100% scan-rate invariant!)
    #    Covers:
    #      (a) All 47 EXCLUDE_CONFIRMED_EXOGENOUS features (11 compounds)
    #      (b) All 58 WARN_QUANT_INTERFERENCE features (21 compounds)
    #      (c) All 11 Quarantined Bruker Q-TOF Ringing Ghosts (+ parent ions!)
    #    Across Bruker HumanSerum (n=4), Bruker Solvent Blanks, & Bruker Empty Tubes!
    # ------------------------------------------------------------------
    print("\n[Step 5] Direct EIC apex extraction across HumanSerum, Bruker Blanks, and Bruker Empty Tubes...", flush=True)
    # Build target list for Pos and Neg separately
    panel_feats = v012[v012["recommended_action"].isin(["EXCLUDE_CONFIRMED_EXOGENOUS", "WARN_QUANT_INTERFERENCE"])].copy()
    panel_feats["panel_group"] = panel_feats["recommended_action"]
    panel_feats["target_id"] = panel_feats["feature_id"]
    panel_feats["target_mz"] = panel_feats["canonical_mz"]
    panel_feats["dionex_rt_min"] = panel_feats["canonical_rt_dionex_min"]
    panel_feats["target_name"] = panel_feats["structural_name"]

    ghost_panel = ghost_df.copy()
    ghost_panel["panel_group"] = "QUARANTINE_RINGING_GHOST"
    ghost_panel["target_id"] = ghost_panel["artifact_id"]
    ghost_panel["target_mz"] = ghost_panel["mz"]
    ghost_panel["dionex_rt_min"] = ghost_panel["rt_dionex_min"]
    ghost_panel["target_name"] = ghost_panel["paper_id"] + " ringing ghost"
    ghost_panel["compound_id"] = ghost_panel["artifact_id"]
    ghost_panel["recommended_action"] = "QUARANTINE_RINGING_GHOST"
    ghost_panel["library_role"] = "QUARANTINE_ARTIFACT"
    ghost_panel["chemical_class"] = "bruker_qtof_ringing_ghost"

    keep_cols = ["target_id", "compound_id", "paper_id", "polarity", "panel_group", "library_role",
                 "recommended_action", "target_name", "chemical_class", "adduct", "target_mz", "dionex_rt_min"]
    all_targets = pd.concat([panel_feats[keep_cols], ghost_panel[keep_cols]], ignore_index=True)

    eic_results = []
    for pol, ser_files, blk_files, tube_files in [
        ("Pos", POS_SERUM_FILES, BRUKER_POS_BLKS, BRUKER_POS_TUBES),
        ("Neg", NEG_SERUM_FILES, BRUKER_NEG_BLKS, BRUKER_NEG_TUBES),
    ]:
        t_pol = all_targets[all_targets["polarity"] == pol].copy().reset_index(drop=True)
        # Expected RT on ColCarlos-Dingyu25m vs Dionex (Bruker 2024 runs are on Dionex RT!)
        t_ser = t_pol.copy()
        t_ser["target_rt_min"] = dionex_to_col(t_pol["dionex_rt_min"].to_numpy())
        t_ref = t_pol.copy()
        t_ref["target_rt_min"] = t_pol["dionex_rt_min"].to_numpy()

        ser_eics = [extract_eic_batch(f, t_ser, ppm_tol=15.0, rt_tol_min=0.75) for f in ser_files]
        blk_eics = [extract_eic_batch(f, t_ref, ppm_tol=15.0, rt_tol_min=0.50) for f in blk_files]
        tub_eics = [extract_eic_batch(f, t_ref, ppm_tol=15.0, rt_tol_min=0.50) for f in tube_files]

        for i in range(len(t_pol)):
            row = t_pol.iloc[i].to_dict()
            s_ints = [e.loc[i, "apex_int"] for e in ser_eics]
            s_ppms = [e.loc[i, "apex_ppm"] for e in ser_eics if e.loc[i, "apex_int"] >= EIC_SNR_MIN_INT]
            s_rts = [e.loc[i, "apex_rt_min"] for e in ser_eics if e.loc[i, "apex_int"] >= EIC_SNR_MIN_INT]
            s_n = sum(1 for x in s_ints if x >= EIC_SNR_MIN_INT)

            b_ints = [e.loc[i, "apex_int"] for e in blk_eics]
            t_ints = [e.loc[i, "apex_int"] for e in tub_eics]

            s_mean = float(np.mean(s_ints))
            b_mean = float(np.mean(b_ints))
            t_mean = float(np.mean(t_ints))
            t_max = float(np.max(t_ints))

            # Use floor of 200 counts (Bruker noise floor) for finite ratio when blank/tube = 0
            floor = 200.0
            row["expected_rt_colcarlos_min"] = round(float(t_ser.loc[i, "target_rt_min"]), 3)
            row["serum_eic_n_reps_ge500"] = int(s_n)
            row["serum_eic_apex_mean"] = round(s_mean, 1)
            row["serum_eic_apex_max"] = round(float(np.max(s_ints)), 1)
            row["serum_eic_obs_rt_min"] = round(float(np.mean(s_rts)), 3) if s_rts else np.nan
            row["serum_eic_ppm_err"] = round(float(np.mean(s_ppms)), 2) if s_ppms else np.nan
            row["bruker_blank_eic_apex_mean"] = round(b_mean, 1)
            row["bruker_tube_eic_apex_mean"] = round(t_mean, 1)
            row["bruker_tube_eic_apex_max"] = round(t_max, 1)
            row["ratio_serum_vs_blank_apex"] = round(s_mean / max(b_mean, floor), 2)
            row["ratio_serum_vs_tube_apex"] = round(s_mean / max(t_mean, floor), 2)
            row["ratio_tube_vs_blank_apex"] = round(t_mean / max(b_mean, floor), 2)
            row["blank_is_zero"] = bool(b_mean < EIC_SNR_MIN_INT)
            row["tube_is_zero"] = bool(t_mean < EIC_SNR_MIN_INT)
            eic_results.append(row)

    eic_df = pd.DataFrame(eic_results)

    # Split into clean specialized audit tables
    exog_eic = eic_df[eic_df["panel_group"] == "EXCLUDE_CONFIRMED_EXOGENOUS"].sort_values(
        ["serum_eic_apex_mean", "bruker_tube_eic_apex_mean"], ascending=[False, False]
    )
    mimic_eic = eic_df[eic_df["panel_group"] == "WARN_QUANT_INTERFERENCE"].sort_values(
        ["chemical_class", "serum_eic_apex_mean"], ascending=[True, False]
    )
    ghost_eic = eic_df[eic_df["panel_group"] == "QUARANTINE_RINGING_GHOST"].copy()

    # Also check aligned MS1 hits for the 11 ringing ghosts under BOTH raw & cal RT (10 & 15 ppm)
    ghost_aligned_cal10, ghost_aligned_raw10, ghost_aligned_cal15 = [], [], []
    for _, g in ghost_eic.iterrows():
        sdf = pos_aligned if g["polarity"] == "Pos" else neg_aligned
        sub = sdf[sdf["n_reps"] >= 3]
        gmz, grt = float(g["target_mz"]), float(g["dionex_rt_min"])
        ppm = np.abs(sub["mz"] - gmz) / gmz * 1e6
        m_cal10 = (ppm <= 10.0) & (np.abs(sub["rt_cal_dionex_min"] - grt) <= RT_TOL_MIN)
        m_raw10 = (ppm <= 10.0) & (np.abs(sub["rt_min"] - grt) <= RT_TOL_MIN)
        m_cal15 = (ppm <= 15.0) & (np.abs(sub["rt_cal_dionex_min"] - grt) <= RT_TOL_MIN)
        ghost_aligned_cal10.append(int(m_cal10.sum()))
        ghost_aligned_raw10.append(int(m_raw10.sum()))
        ghost_aligned_cal15.append(int(m_cal15.sum()))
    ghost_eic["aligned_ms1_hits_cal10ppm_ge3"] = ghost_aligned_cal10
    ghost_eic["aligned_ms1_hits_raw10ppm_ge3"] = ghost_aligned_raw10
    ghost_eic["aligned_ms1_hits_cal15ppm_ge3"] = ghost_aligned_cal15

    # Attach aligned MS1 detection flag (cal10ppm_ge3) to exog_eic and mimic_eic
    cal10_set = set(hits_cal10["feature_id"])
    raw10_set = set(hits_raw10["feature_id"])
    exog_eic["in_aligned_cal10_ge3"] = exog_eic["target_id"].isin(cal10_set)
    exog_eic["in_aligned_raw10_ge3"] = exog_eic["target_id"].isin(raw10_set)
    mimic_eic["in_aligned_cal10_ge3"] = mimic_eic["target_id"].isin(cal10_set)
    mimic_eic["in_aligned_raw10_ge3"] = mimic_eic["target_id"].isin(raw10_set)

    exog_eic.to_csv(os.path.join(OUT_DIR, "serum_confirmed_exogenous_eic_analysis.csv"), index=False)
    mimic_eic.to_csv(os.path.join(OUT_DIR, "serum_endogenous_mimics_analysis.csv"), index=False)
    ghost_eic.to_csv(os.path.join(OUT_DIR, "serum_ringing_ghosts_check.csv"), index=False)

    print("\n=== Confirmed Exogenous Contaminants (Top 15 features by HumanSerum EIC apex) ===", flush=True)
    print(exog_eic[["paper_id", "polarity", "target_name", "adduct", "target_mz", "serum_eic_n_reps_ge500", "serum_eic_apex_mean", "bruker_blank_eic_apex_mean", "bruker_tube_eic_apex_mean", "ratio_serum_vs_blank_apex", "ratio_serum_vs_tube_apex", "in_aligned_cal10_ge3"]].head(15).to_string(index=False), flush=True)

    print("\n=== Endogenous Lipid Mimics (WARN_QUANT_INTERFERENCE, Primary Adducts) ===", flush=True)
    # Pick strongest/representative feature per compound for concise console display
    mimic_cmp = mimic_eic.sort_values("serum_eic_apex_mean", ascending=False).groupby("compound_id", as_index=False).first()
    mimic_cmp = mimic_cmp.sort_values(["chemical_class", "serum_eic_apex_mean"], ascending=[True, False])
    mimic_cmp.to_csv(os.path.join(OUT_DIR, "serum_endogenous_mimics_by_compound.csv"), index=False)
    print(mimic_cmp[["compound_id", "polarity", "target_name", "adduct", "serum_eic_n_reps_ge500", "serum_eic_apex_mean", "bruker_blank_eic_apex_mean", "bruker_tube_eic_apex_mean", "ratio_serum_vs_blank_apex", "ratio_serum_vs_tube_apex", "in_aligned_cal10_ge3"]].to_string(index=False), flush=True)

    print("\n=== 11 Quarantined Bruker Q-TOF Ringing Ghosts in HumanSerum ===", flush=True)
    print(ghost_eic[["target_id", "paper_id", "polarity", "target_mz", "dionex_rt_min", "serum_eic_n_reps_ge500", "serum_eic_apex_mean", "bruker_tube_eic_apex_mean", "aligned_ms1_hits_cal10ppm_ge3", "aligned_ms1_hits_cal15ppm_ge3"]].to_string(index=False), flush=True)

    # ------------------------------------------------------------------
    # 6. Write Machine-Readable Summary JSON
    # ------------------------------------------------------------------
    def summarize_cfg(cfg_name):
        h = hits_by_cfg[cfg_name]
        return {
            "total_feature_hits": int(len(h)),
            "total_compound_hits": int(h["compound_id"].nunique()),
            "by_polarity": {
                "Pos": int((h["polarity"] == "Pos").sum()),
                "Neg": int((h["polarity"] == "Neg").sum()),
            },
            "by_library_role": {
                "PRIMARY_MS2_TOTAL": int(h["library_role"].str.startswith("PRIMARY_MS2").sum()),
                "PRIMARY_MS2_CORE": int((h["library_role"] == "PRIMARY_MS2_CORE").sum()),
                "PRIMARY_MS2_EXTENDED": int((h["library_role"] == "PRIMARY_MS2_EXTENDED").sum()),
                "CANDIDATE_MS1_POOL": int((h["library_role"] == "CANDIDATE_MS1_POOL").sum()),
                "CANDIDATE_MS1_Only": int((h["candidate_substatus"] == "MS1_Only").sum()),
                "CANDIDATE_C_LowSignal_Only": int((h["candidate_substatus"] == "C_LowSignal_Only").sum()),
            },
            "by_recommended_action": {
                "EXCLUDE_CONFIRMED_EXOGENOUS": int((h["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS").sum()),
                "EXCLUDE_SOLVENT_BACKGROUND": int((h["recommended_action"] == "EXCLUDE_SOLVENT_BACKGROUND").sum()),
                "EXCLUDE_UNANNOTATED_LEACHABLE": int((h["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE").sum()),
                "WARN_QUANT_INTERFERENCE": int((h["recommended_action"] == "WARN_QUANT_INTERFERENCE").sum()),
            },
            "compounds_by_recommended_action": {
                act: int(h[h["recommended_action"] == act]["compound_id"].nunique())
                for act in ["EXCLUDE_CONFIRMED_EXOGENOUS", "EXCLUDE_SOLVENT_BACKGROUND", "EXCLUDE_UNANNOTATED_LEACHABLE", "WARN_QUANT_INTERFERENCE"]
            },
        }

    # Check exact conservation across every config
    for cfg_name in hits_by_cfg:
        s = summarize_cfg(cfg_name)
        assert s["by_library_role"]["PRIMARY_MS2_TOTAL"] == s["by_library_role"]["PRIMARY_MS2_CORE"] + s["by_library_role"]["PRIMARY_MS2_EXTENDED"]
        assert s["total_feature_hits"] == s["by_library_role"]["PRIMARY_MS2_TOTAL"] + s["by_library_role"]["CANDIDATE_MS1_POOL"]
        assert s["total_feature_hits"] == sum(s["by_recommended_action"].values())
        assert s["total_feature_hits"] == sum(s["by_polarity"].values())

    valid_res = val_cal_df.dropna(subset=["residual_after_splash_cal_min"])
    summary_json = {
        "pilot": "Pilot B - Human Serum Small-Sample Lipidomics Screening Validation",
        "reference_db": f"Lipid CAT ({REF_DB_DIR})",
        "dataset": {
            "platform": "Bruker maXis II Q-TOF",
            "column_gradient": "ColCarlos-Dingyu25m (25 min lipidomics gradient)",
            "acquisition_date": "2026-02-22",
            "pos_files": [m["file"] for m in pos_metas],
            "neg_files": [m["file"] for m in neg_metas],
            "n_pos_reps": len(pos_metas),
            "n_neg_reps": len(neg_metas),
            "total_ms2_scans_across_all_8_files": int(sum(m["n_ms2_total"] for m in pos_metas + neg_metas)),
            "ms2_screening_status": "N/A - All 8 HumanSerum files (and all HumanSerum files in raw_data) are MS1-only (0 MS2 scans)",
            "same_day_paired_blank_available": False,
            "reference_blank_comparator": "Bruker maXis II solvent blanks (Pos: 2024-10-27 n=7/3; Neg: 2024-10-23 n=1) + Bruker Empty Eppendorf Tube extracts",
        },
        "aligned_serum_ms1_counts": {
            "pos_total": int(len(pos_aligned)),
            "pos_ge3_of_4": int((pos_aligned["n_reps"] >= 3).sum()),
            "pos_4_of_4": int((pos_aligned["n_reps"] == 4).sum()),
            "neg_total": int(len(neg_aligned)),
            "neg_ge3_of_4": int((neg_aligned["n_reps"] >= 3).sum()),
            "neg_4_of_4": int((neg_aligned["n_reps"] == 4).sum()),
        },
        "rt_calibration": {
            "method": "Independent piecewise-linear mapping from 9 ColCarlos-Dingyu25m SPLASH deuterated lipid standards (2026-02-21)",
            "n_splash_anchors_detected": int(splash_cal_df["obs_rt_colcarlos_min"].notna().sum()),
            "splash_rt_shift_range_min": [
                round(float(splash_cal_df["rt_shift_colcarlos_minus_dionex_min"].min()), 3),
                round(float(splash_cal_df["rt_shift_colcarlos_minus_dionex_min"].max()), 3),
            ],
            "splash_rt_shift_median_min": round(float(splash_cal_df["rt_shift_colcarlos_minus_dionex_min"].median()), 3),
            "independent_serum_anchors_tested": int(len(valid_res)),
            "independent_serum_raw_abs_drt_median_min": round(float(valid_res["rt_shift_colcarlos_minus_dionex_min"].abs().median()), 3) if len(valid_res) else None,
            "independent_serum_cal_abs_residual_median_min": round(float(valid_res["residual_after_splash_cal_min"].abs().median()), 3) if len(valid_res) else None,
        },
        "frozen_screening_rules": {
            "primary_ppm_tol": PRIMARY_PPM_TOL,
            "sensitivity_ppm_tol": SENSITIVITY_PPM_TOL,
            "rt_tol_min": RT_TOL_MIN,
            "min_reps_primary": MIN_REPS_PRIMARY,
            "v012_totals": {
                "features": 1589,
                "primary_ms2_features": 574,
                "primary_ms2_core": 470,
                "primary_ms2_extended": 104,
                "ms1_candidate_pool": 1015,
                "quarantine_bruker_ringing_ghosts": 11,
            },
        },
        "screening_results": {cfg: summarize_cfg(cfg) for cfg in hits_by_cfg},
        "ringing_ghosts_audit": {
            "n_total_quarantined_ghosts": 11,
            "n_detected_aligned_cal10ppm_ge3": int((ghost_eic["aligned_ms1_hits_cal10ppm_ge3"] > 0).sum()),
            "n_detected_aligned_raw10ppm_ge3": int((ghost_eic["aligned_ms1_hits_raw10ppm_ge3"] > 0).sum()),
            "n_detected_aligned_cal15ppm_ge3": int((ghost_eic["aligned_ms1_hits_cal15ppm_ge3"] > 0).sum()),
            "n_detected_eic_ge3_of_4": int((ghost_eic["serum_eic_n_reps_ge500"] >= 3).sum()),
            "detected_ghost_ids_eic_ge3": ghost_eic[ghost_eic["serum_eic_n_reps_ge500"] >= 3]["target_id"].tolist(),
        },
        "elapsed_sec": round(time.time() - t_start, 2),
    }

    with open(os.path.join(OUT_DIR, "pilot_serum_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary_json, fh, indent=2)

    print(f"\nDone in {time.time() - t_start:.1f}s! All tables & JSON saved to {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
