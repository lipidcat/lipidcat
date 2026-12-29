import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, glob, time, re
import numpy as np
import pandas as pd
import pyopenms as oms

MZML_DIR = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/mzml_ms1")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1")
os.makedirs(OUT_DIR, exist_ok=True)

REF_PATH = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")

# 9 SPLASH standards used for RT standardization in Paper Table S20 (excluding LPE, PS, Chol, PA, PE)
SPLASH_ANCHORS = [
    ("LPC_18:1_d7", 529.3994, 4.85),
    ("MG_18:1_d7",  364.3429, 5.91),
    ("PI_15:0-18:1_d7", 847.6036, 10.86),
    ("PG_15:0-18:1_d7", 759.5875, 11.17),
    ("SM_18:1_d9",  738.6470, 11.92),
    ("PC_15:0-18:1_d7", 753.6134, 12.75),
    ("DG_15:0-18:1_d7", 605.5844, 15.78),
    ("TG_15:0-18:1_d7", 829.7985, 21.24),
    ("CE_18:1_d7",  675.6779, 22.08),
]

QC_ANCHORS = [
    ("Erucamide",  338.34174, 8.3),
    ("Alcanox240", 680.48022, 13.7),
    ("Irgafos168", 647.45876, 17.8),
    ("Irganox1010",1194.81790, 12.5),
]

def classify_file(bn):
    if "Blank-Solvent" in bn:
        return "Blank_20241027"
    if "E27n30" in bn:
        return "E27n30_20241027"
    if "E27-BX_MS1_Full-4uL" in bn:
        return "E27_4uL_20241123"
    if "E27-BX_MS1_Full-1uL" in bn:
        return "E27_1uL_20241123"
    if "E30-BX_MS1_Full-4uL" in bn:
        return "E30_4uL_20241123"
    if "E30-BX_MS1_Full-1uL" in bn:
        return "E30_1uL_20241123"
    return "Other"

def find_features_one(mzml_path):
    t0 = time.time()
    filt = oms.MSExperiment()
    opt = oms.PeakFileOptions()
    opt.setMSLevels([1])
    opt.setRTRange(oms.DRange1(oms.DPosition1(12.0), oms.DPosition1(1500.0)))
    opt.setIntensityRange(oms.DRange1(oms.DPosition1(200.0), oms.DPosition1(1e12)))
    fh = oms.MzMLFile()
    fh.setOptions(opt)
    fh.load(mzml_path, filt)
    filt.updateRanges()

    mtd = oms.MassTraceDetection()
    p = mtd.getDefaults()
    p.setValue("mass_error_ppm", 15.0)
    p.setValue("noise_threshold_int", 400.0)
    p.setValue("chrom_peak_snr", 3.0)
    p.setValue("min_trace_length", 3.0)
    mtd.setParameters(p)
    traces = []
    mtd.run(filt, traces, 0)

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

    # QC anchor check on fmap
    fm_mzs = np.array([f.getMZ() for f in fmap])
    fm_rts = np.array([f.getRT() / 60.0 for f in fmap])
    fm_ints = np.array([f.getIntensity() for f in fmap])

    qc = {"file": os.path.basename(mzml_path), "group": classify_file(os.path.basename(mzml_path)), "n_features": fmap.size(), "sec": round(time.time() - t0, 2)}
    for name, tmz, trt in QC_ANCHORS + SPLASH_ANCHORS:
        m = (np.abs(fm_mzs - tmz) / tmz * 1e6 <= 20.0) & (np.abs(fm_rts - trt) <= 1.2)
        if np.any(m):
            best = np.argmax(fm_ints[m])
            obs_mz = fm_mzs[m][best]
            obs_rt = fm_rts[m][best]
            qc[f"{name}_ppm"] = round((obs_mz - tmz) / tmz * 1e6, 2)
            qc[f"{name}_rt"] = round(obs_rt, 3)
            qc[f"{name}_int"] = float(fm_ints[m][best])
        else:
            qc[f"{name}_ppm"] = np.nan
            qc[f"{name}_rt"] = np.nan
            qc[f"{name}_int"] = 0.0
    return fmap, qc

CACHE_FMAPS = os.path.join(OUT_DIR, "per_file_fmaps.parquet")
mzmls = sorted(glob.glob(os.path.join(MZML_DIR, "*.mzML")))
print(f"Found {len(mzmls)} mzML files in {MZML_DIR}", flush=True)

fmaps = []
qcs = []
if os.path.exists(CACHE_FMAPS) and os.path.exists(os.path.join(OUT_DIR, "ms1_per_file_qc.csv")):
    print("Loading cached per-file features...", flush=True)
    cdf_cache = pd.read_parquet(CACHE_FMAPS)
    qc_df = pd.read_csv(os.path.join(OUT_DIR, "ms1_per_file_qc.csv"))
    qcs = qc_df.to_dict("records")
    for fi in range(len(qcs)):
        fm = oms.FeatureMap()
        sub = cdf_cache[cdf_cache["file_idx"] == fi]
        for mz, rt_s, inten, ch in zip(sub["mz"], sub["rt_s"], sub["intensity"], sub["charge"]):
            f = oms.Feature()
            f.setMZ(float(mz))
            f.setRT(float(rt_s))
            f.setIntensity(float(inten))
            f.setCharge(int(ch))
            fm.push_back(f)
        fm.setUniqueIds()
        fmaps.append(fm)
else:
    cache_rows = []
    for fi, p in enumerate(mzmls):
        fm, qc = find_features_one(p)
        fmaps.append(fm)
        qcs.append(qc)
        for f in fm:
            cache_rows.append((fi, f.getMZ(), f.getRT(), f.getIntensity(), f.getCharge()))
        print(f"  {qc['group']:18s} | {qc['file'][:45]} | n={qc['n_features']:5d} | Eruc_ppm={qc['Erucamide_ppm']} rt={qc['Erucamide_rt']} | PC_d7_rt={qc['PC_15:0-18:1_d7_rt']} | {qc['sec']}s", flush=True)
    qc_df = pd.DataFrame(qcs)
    qc_df.to_csv(os.path.join(OUT_DIR, "ms1_per_file_qc.csv"), index=False)
    pd.DataFrame(cache_rows, columns=["file_idx", "mz", "rt_s", "intensity", "charge"]).to_parquet(CACHE_FMAPS, index=False)

# Cross-file RT Warping + Feature Linking via FeatureGroupingAlgorithmKD
ref_idx = [i for i, q in enumerate(qcs) if q["group"] == "E27n30_20241027"][0]
print(f"\nLinking {len(fmaps)} feature maps via FeatureGroupingAlgorithmKD (warp=true)...", flush=True)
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
print(f"Aligned ConsensusMap: {cmap.size()} consensus features across {len(fmaps)} files", flush=True)

# Export aligned table
rows = []
groups = [q["group"] for q in qcs]
fnames = [q["file"] for q in qcs]
for idx_cf, cf in enumerate(cmap):
    intens = [0.0] * len(fmaps)
    sub_mzs, sub_rts = [], []
    for fh in cf.getFeatureList():
        mi = fh.getMapIndex()
        intens[mi] = fh.getIntensity()
        sub_mzs.append(fh.getMZ())
        sub_rts.append(fh.getRT() / 60.0)
    row = {
        "feature_id": f"F{idx_cf+1:05d}",
        "mz": float(cf.getMZ()),
        "rt_min": float(cf.getRT() / 60.0),
        "mz_sd_ppm": float(np.std(sub_mzs) / cf.getMZ() * 1e6) if len(sub_mzs) > 1 else 0.0,
        "rt_sd_min": float(np.std(sub_rts)) if len(sub_rts) > 1 else 0.0,
        "charge": int(cf.getCharge()),
        "n_files": len(sub_mzs),
    }
    # Group summaries
    for gname in sorted(set(groups)):
        g_vals = [intens[i] for i, g in enumerate(groups) if g == gname]
        nz = [v for v in g_vals if v > 0]
        row[f"{gname}_n"] = len(nz)
        row[f"{gname}_mean"] = float(np.mean(g_vals))
        row[f"{gname}_max"] = float(np.max(g_vals))
        if len(g_vals) > 1:
            row[f"{gname}_sd"] = float(np.std(g_vals, ddof=1))
    rows.append(row)

df = pd.DataFrame(rows)
# Compute fold changes & 4uL/1uL injection ratios
blk_floor = np.maximum(df["Blank_20241027_mean"], 400.0)
df["FC_E27n30_vs_Blk"] = df["E27n30_20241027_mean"] / blk_floor
df["FC_E27_4uL_vs_Blk"] = df["E27_4uL_20241123_mean"] / blk_floor
df["FC_E30_4uL_vs_Blk"] = df["E30_4uL_20241123_mean"] / blk_floor
df["Ratio_E27_4vs1"] = df["E27_4uL_20241123_mean"] / np.maximum(df["E27_1uL_20241123_mean"], 400.0)
df["Ratio_E30_4vs1"] = df["E30_4uL_20241123_mean"] / np.maximum(df["E30_1uL_20241123_mean"], 400.0)
df["max_sample_mean"] = df[["E27n30_20241027_mean", "E27_4uL_20241123_mean", "E30_4uL_20241123_mean"]].max(axis=1)

# === Adduct, Dimer & Polymer Homologue Grouping ===
# Identify co-eluting adduct pairs (|dRT| <= 0.12 min) and homologue chains (PPG 58.04186, PEG 44.02621, PDMS 74.01885)
ADDUCT_DIFFS = [
    ("+NH4 vs +H", 17.02655),
    ("+Na vs +H",  21.98194),
    ("+K vs +H",   37.95588),
    ("-H2O vs +H", -18.01056),
]
HOMOLOGUE_STEPS = [
    ("PEG(C2H4O)", 44.02621),
    ("PPG(C3H6O)", 58.04186),
    ("PDMS(C2H6OSi)", 74.01885),
]
cand_mask = (df["max_sample_mean"] >= 5000) & (
    (df["FC_E27n30_vs_Blk"] >= 2.0) | (df["FC_E27_4uL_vs_Blk"] >= 2.0) | (df["FC_E30_4uL_vs_Blk"] >= 2.0)
)
sub = df[cand_mask].copy().reset_index()
adduct_notes = {i: [] for i in df.index}
homol_notes = {i: [] for i in df.index}
sub_mzs = sub["mz"].values
sub_rts = sub["rt_min"].values
sub_orig_idx = sub["index"].values

for a in range(len(sub)):
    # Co-eluting adduct/dimer check
    co = np.where((np.abs(sub_rts - sub_rts[a]) <= 0.12) & (np.arange(len(sub)) != a))[0]
    for b in co:
        dm = sub_mzs[b] - sub_mzs[a]
        for label, delta in ADDUCT_DIFFS:
            if abs(dm - delta) <= max(0.01, sub_mzs[b] * 15e-6):
                adduct_notes[sub_orig_idx[b]].append(f"{label} of {df.at[sub_orig_idx[a], 'feature_id']}")
        # Gas-phase dimer check: [2M+H]+ = 2*[M+H]+ - H+ (1.00728), [2M+Na]+ = 2*[M+H]+ + Na - 2H (+20.97467)
        if abs(sub_mzs[b] - (2 * sub_mzs[a] - 1.00728)) <= max(0.015, sub_mzs[b] * 15e-6):
            adduct_notes[sub_orig_idx[b]].append(f"[2M+H]+ dimer of {df.at[sub_orig_idx[a], 'feature_id']}")
        if abs(sub_mzs[b] - (2 * sub_mzs[a] + 20.97467)) <= max(0.015, sub_mzs[b] * 15e-6):
            adduct_notes[sub_orig_idx[b]].append(f"[2M+Na]+ dimer of {df.at[sub_orig_idx[a], 'feature_id']}")
    # Homologue step check (next unit elutes slightly later or within +/- 2.5 min)
    for hname, step in HOMOLOGUE_STEPS:
        hits_h = np.where((np.abs((sub_mzs - sub_mzs[a]) - step) <= 0.012) & (np.abs(sub_rts - sub_rts[a]) <= 2.5))[0]
        if len(hits_h) > 0:
            homol_notes[sub_orig_idx[a]].append(hname)
            for b in hits_h:
                homol_notes[sub_orig_idx[b]].append(hname)

df["adduct_dimer_rel"] = ["; ".join(sorted(set(adduct_notes[i]))[:3]) for i in df.index]
df["homologue_series"] = ["; ".join(sorted(set(homol_notes[i]))) for i in df.index]

# SPLASH RT Standardization (piecewise linear to Paper Table S20 reference RTs)
ref_qc = qcs[ref_idx]
splash_pairs = [(ref_qc[f"{name}_rt"], paper_rt) for name, _, paper_rt in SPLASH_ANCHORS if pd.notna(ref_qc[f"{name}_rt"])]
splash_pairs.sort(key=lambda x: x[0])
print("\nReference SPLASH RTs observed in E27n30 (obs, paper):", splash_pairs)
if len(splash_pairs) >= 3:
    obs_x = np.array([0.0] + [p[0] for p in splash_pairs] + [25.0])
    ref_y = np.array([0.0] + [p[1] for p in splash_pairs] + [25.0])
    df["rt_splash_aligned_min"] = np.interp(df["rt_min"].values, obs_x, ref_y)
else:
    df["rt_splash_aligned_min"] = df["rt_min"]

df.to_parquet(os.path.join(OUT_DIR, "aligned_ms1_features.parquet"), index=False)
df.to_csv(os.path.join(OUT_DIR, "aligned_ms1_features.csv"), index=False)

# === Self-check against 204 Pos UBQ from paper ===
ref = pd.read_csv(REF_PATH)
is_pos = ref["Ion adduct"].astype(str).str.contains(r"\]\+|\]2\+", regex=True)
pos_ref = ref[is_pos].copy().reset_index(drop=True)
print(f"\n=== Self-check vs Paper 204 Pos UBQ (n={len(pos_ref)}) ===")

fm_mzs = df["mz"].values
fm_rts = df["rt_min"].values
matches = []
for idx_r, r in pos_ref.iterrows():
    tmz, trt = float(r["m/z"]), float(r["Average TR (min)"])
    d_ppm = np.abs(fm_mzs - tmz) / tmz * 1e6
    d_rt = np.abs(fm_rts - trt)
    cand = np.where((d_ppm <= 20.0) & (d_rt <= 0.6))[0]
    if len(cand) > 0:
        # pick highest E27n30 or sample intensity among close matches
        best = cand[np.argmax(df["max_sample_mean"].values[cand])]
        row_m = df.iloc[best]
        matches.append({
            "Contaminant_ID": r["Contaminant ID"],
            "paper_mz": tmz,
            "paper_rt": trt,
            "paper_std_rt": r["Standardized average TR"],
            "adduct": r["Ion adduct"],
            "name": str(r["Structural Identity (if available)"]).replace("\n", " "),
            "matched_fid": row_m["feature_id"],
            "obs_mz": row_m["mz"],
            "err_ppm": (row_m["mz"] - tmz) / tmz * 1e6,
            "obs_rt": row_m["rt_min"],
            "err_rt": row_m["rt_min"] - trt,
            "E27n30_int": row_m["E27n30_20241027_mean"],
            "E27_4uL_mean": row_m["E27_4uL_20241123_mean"],
            "E30_4uL_mean": row_m["E30_4uL_20241123_mean"],
            "Blk_mean": row_m["Blank_20241027_mean"],
            "FC_E27n30": row_m["FC_E27n30_vs_Blk"],
            "FC_E27_4uL": row_m["FC_E27_4uL_vs_Blk"],
            "FC_E30_4uL": row_m["FC_E30_4uL_vs_Blk"],
            "Ratio_E27_4vs1": row_m["Ratio_E27_4vs1"],
            "n_files": row_m["n_files"],
        })
    else:
        matches.append({
            "Contaminant_ID": r["Contaminant ID"],
            "paper_mz": tmz, "paper_rt": trt, "paper_std_rt": r["Standardized average TR"],
            "adduct": r["Ion adduct"], "name": str(r["Structural Identity (if available)"]).replace("\n", " "),
            "matched_fid": None,
        })

mdf = pd.DataFrame(matches)
mdf.to_csv(os.path.join(OUT_DIR, "paper_204pos_ubq_match.csv"), index=False)

found = mdf[mdf["matched_fid"].notna()]
pass_fc2 = found[(found["FC_E27n30"] >= 2.0) | (found["FC_E27_4uL"] >= 2.0) | (found["FC_E30_4uL"] >= 2.0)]
pass_fc2_e27n30 = found[found["FC_E27n30"] >= 2.0]
pass_e27_and_e30 = found[(found["FC_E27_4uL"] >= 2.0) & (found["FC_E30_4uL"] >= 2.0)]

print(f"  Aligned MS1 recall (<=20ppm, <=0.6m): {len(found)}/{len(pos_ref)} ({len(found)/len(pos_ref)*100:.1f}%)")
print(f"  Pass FC>=2 vs Blank (any sample):     {len(pass_fc2)}/{len(pos_ref)} ({len(pass_fc2)/len(pos_ref)*100:.1f}%)")
print(f"  Pass FC>=2 in E27n30 (same-day blk):  {len(pass_fc2_e27n30)}/{len(pos_ref)} ({len(pass_fc2_e27n30)/len(pos_ref)*100:.1f}%)")
print(f"  Pass FC>=2 in BOTH E27 & E30 (4uL):   {len(pass_e27_and_e30)}/{len(pos_ref)} ({len(pass_e27_and_e30)/len(pos_ref)*100:.1f}%)")
print(f"  Mass error vs paper: median={found['err_ppm'].median():+.2f} ppm, IQR=[{found['err_ppm'].quantile(0.25):+.2f}, {found['err_ppm'].quantile(0.75):+.2f}] ppm")
print(f"  RT diff vs paper:    median={found['err_rt'].median():+.3f} min, IQR=[{found['err_rt'].quantile(0.25):+.3f}, {found['err_rt'].quantile(0.75):+.3f}] min")
print(f"  Alignment precision across files (matched): median mz_sd={df.loc[df['feature_id'].isin(found['matched_fid']), 'mz_sd_ppm'].median():.2f} ppm, median rt_sd={df.loc[df['feature_id'].isin(found['matched_fid']), 'rt_sd_min'].median():.3f} min")

# Print missed targets
missed = mdf[mdf["matched_fid"].isna()]
if len(missed) > 0:
    print(f"\n  Missed {len(missed)} targets:")
    print(missed[["Contaminant_ID", "paper_mz", "paper_rt", "adduct", "name"]].to_string(index=False))

# Print untargeted candidate contaminant counts under different filter criteria
cand_e27n30 = df[(df["E27n30_20241027_mean"] >= 5000) & (df["FC_E27n30_vs_Blk"] >= 2.0)]
cand_all3 = df[(df["E27n30_20241027_mean"] >= 5000) & (df["E27_4uL_20241123_n"] == 3) & (df["E30_4uL_20241123_n"] == 3) & (df["FC_E27n30_vs_Blk"] >= 2.0) & (df["FC_E27_4uL_vs_Blk"] >= 2.0) & (df["FC_E30_4uL_vs_Blk"] >= 2.0)]
cand_all3_scale = cand_all3[(cand_all3["Ratio_E27_4vs1"] >= 1.5) & (cand_all3["Ratio_E30_4vs1"] >= 1.5)]
print(f"\n=== Untargeted Contaminant Discovery Summary ===")
print(f"  Total aligned features: {len(df)}")
print(f"  E27n30 >=5e3 & FC>=2 vs same-day Blank: {len(cand_e27n30)}")
print(f"  Ubiquitous across E27n30 + E27(3/3) + E30(3/3) & FC>=2: {len(cand_all3)}")
print(f"  + scales >=1.5x with 4uL vs 1uL injection: {len(cand_all3_scale)}")
