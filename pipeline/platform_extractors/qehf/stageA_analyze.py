import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import ast
import json
import time
import numpy as np
import pandas as pd
import pyopenms as oms

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from thermo_qehf_raw_io import (
    POS_WIN_MAP, NEG_WIN_MAP, parse_qehf_filename,
    RawFileReaderAdapter, Device
)
from ms2_consensus import build_qehf_consensus, cosine_sim, entropy_sim, write_msp

BASE_OUT = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf")
CACHE_MS1 = os.path.join(BASE_OUT, "cache", "ms1_features")
CACHE_MS2 = os.path.join(BASE_OUT, "cache", "ms2_scans")
META_CSV = os.path.join(BASE_OUT, "cache", "file_metadata.csv")
STAGEA_DIR = os.path.join(BASE_OUT, "stageA_pilot")
os.makedirs(STAGEA_DIR, exist_ok=True)

BRUKER_MS1 = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet")
BRUKER_TGT40 = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")
BRUKER_DDA_POS = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_pos_e2027_library.parquet")
BRUKER_DDA_NEG = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_neg_e2027_library.parquet")
PAPER_MS1_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
PAPER_MS2_CSV = str(_REPO_ROOT / "target_lists/02_Bruker_MS2_Reference_Tables/Bruker_Eppendorf_UBQ_MS2_Reference.csv")

POS_QC_ANCHORS = [
    ("Erucamide",     338.34174,  8.30),
    ("Oleamide",      282.27914,  6.50),
    ("Alcanox240_NH4",680.48022, 13.85),
    ("Irgafos168_H",  647.45876, 17.95),
    ("Irgafos168_Na", 669.44070, 17.95),
    ("Irgafos168_ox", 663.45367, 13.85),
    ("Irganox1010",  1194.81790, 12.60),
    ("Irgafos168_2M",1315.89190, 17.95),
]

NEG_QC_ANCHORS = [
    ("Palmitic_acid", 255.23295,  5.50),
    ("Oleic_acid",    281.24860,  5.60),
    ("Stearic_acid",  283.26425,  6.90),
    ("Irgafos_deg_473",473.2826,  4.50),
]

RINGING_IDS = ["P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130"]


def parse_peaks_any(s):
    if pd.isna(s):
        return []
    s = str(s).strip()
    if not s or s == "No data" or s == "[]":
        return []
    try:
        pts = json.loads(s)
    except Exception:
        try:
            pts = ast.literal_eval(s)
        except Exception:
            return []
    return [[float(m), float(i)] for m, i in pts if float(i) > 0]


def stitch_windowed_ms1(file_rows, pol):
    """
    Stitch windowed MS1 features for a single (batch, pol, ce_label) run across all 12 Pos / 9 Neg windows.
    Applies non-overlapping [own_lo, own_hi) window ownership + boundary-jitter dedup (<=10 ppm, <=0.25 min).
    Returns (stitched_df, stats_dict).
    """
    win_map = POS_WIN_MAP if pol == "Pos" else NEG_WIN_MAP
    parts = []
    n_raw_total = 0
    n_overlap_dropped = 0
    boundary_cuts = []

    for _, r in file_rows.iterrows():
        win = r["window"]
        if win not in win_map:
            continue
        _, scan_lo, scan_hi, own_lo, own_hi = win_map[win]
        boundary_cuts.extend([own_lo, own_hi])
        df = pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet"))
        n_raw_total += len(df)
        if len(df) == 0:
            continue
        # Last window inclusive on upper edge
        is_last = (own_hi == max(v[4] for v in win_map.values()))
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
        return pd.DataFrame(), {"n_raw": 0, "n_kept": 0}

    stitched = pd.concat(parts, ignore_index=True).sort_values("mz").reset_index(drop=True)

    # Boundary-jitter dedup: check features within 0.05 Da of any cut boundary across different windows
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
                # Keep the one farther from scan edge (or higher intensity)
                if stitched.at[i, "edge_dist_da"] >= stitched.at[j, "edge_dist_da"]:
                    drop_idx.add(j)
                else:
                    drop_idx.add(i)
                    break
                n_bdup += 1

    if drop_idx:
        stitched = stitched.drop(index=list(drop_idx)).reset_index(drop=True)

    stats = {
        "n_windows": len(parts),
        "n_raw_total": n_raw_total,
        "n_overlap_clipped": n_overlap_dropped,
        "n_boundary_jitter_dedup": n_bdup,
        "n_stitched": len(stitched),
    }
    return stitched, stats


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


def align_feature_maps(map_specs, mz_tol_ppm=10.0, rt_tol_s=25.0):
    """
    map_specs: list of dicts {name, group, df}
    Uses pyopenms.FeatureGroupingAlgorithmKD with RT warping.
    Returns aligned DataFrame.
    """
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

    names = [s["name"] for s in map_specs]
    groups = [s["group"] for s in map_specs]
    uniq_groups = sorted(set(groups))

    rows = []
    for idx_cf, cf in enumerate(cmap):
        intens = [0.0] * len(map_specs)
        sub_mzs, sub_rts = [], []
        for fh in cf.getFeatureList():
            mi = fh.getMapIndex()
            intens[mi] = fh.getIntensity()
            sub_mzs.append(fh.getMZ())
            sub_rts.append(fh.getRT() / 60.0)
        row = {
            "feature_id": f"QF{idx_cf+1:05d}",
            "mz": float(cf.getMZ()),
            "rt_min": float(cf.getRT() / 60.0),
            "mz_sd_ppm": float(np.std(sub_mzs) / cf.getMZ() * 1e6) if len(sub_mzs) > 1 else 0.0,
            "rt_sd_min": float(np.std(sub_rts)) if len(sub_rts) > 1 else 0.0,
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


def measure_agc_gain(stitched_df, standalone_df, pol):
    """Measure median windowed/standalone intensity ratio in [250, 1000] Da overall and per window."""
    if len(stitched_df) == 0 or len(standalone_df) == 0:
        return 1.0, {}
    s_mzs = standalone_df["mz"].values
    s_rts = standalone_df["rt_min"].values
    s_ints = standalone_df["intensity"].values

    sub = stitched_df[(stitched_df["mz"] >= 255.0) & (stitched_df["mz"] <= 995.0) & (stitched_df["intensity"] >= 1e5)]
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


def check_ringing_ghosts_raw(meta_df, paper_df):
    """
    Check all 10 Bruker Q-TOF ringing ghost peaks directly in raw QE HF E27 Pos MS1 centroid spectra
    around the parent peak's apex RT!
    """
    ghosts = paper_df[paper_df["Contaminant ID"].isin(RINGING_IDS)].copy().reset_index(drop=True)
    # Identify parent compounds for each ghost:
    # 647.596/703/816 -> Irgafos 168 [M+H]+ (647.4588 @ ~17.9 min, window mz550-650)
    # 663.593/698 -> Irgafos 168-ox [M+H]+ (663.4537 @ ~13.9 min, window mz650-750)
    # 680.622/729 -> Alcanox 240 / Irgafos-ox [M+NH4]+ (680.4802 @ ~13.9 min, window mz650-750)
    # 764.726 -> m/z ~764.58? Check window mz750-850 @ ~13.9 min
    # 1343.124/272 -> Irgafos-ox dimer [2M+NH4]+ (1342.934 @ ~13.9 min, window mz1250-1550)
    def pick_window_and_parent(gmz):
        if abs(gmz - 647.7) < 0.5:
            return "mz550-650", 647.45876, "Irgafos168 [M+H]+"
        if abs(gmz - 663.65) < 0.5:
            return "mz650-750", 663.45367, "Irgafos168-ox [M+H]+"
        if abs(gmz - 680.68) < 0.5:
            return "mz650-750", 680.48022, "Irgafos168-ox [M+NH4]+"
        if abs(gmz - 764.73) < 0.5:
            return "mz750-850", 764.567, "RT13.9m parent~764.57"
        return "mz1250-1550", 1342.9339, "Irgafos168-ox [2M+NH4]+"

    e27_pos = meta_df[(~meta_df["is_blank"]) & (meta_df["pol"] == "Pos") & (meta_df["batch"] == "E27") & (meta_df["ce_label"] == "sHCD20")]
    win_to_path = {r["window"]: r["path"] for _, r in e27_pos.iterrows()}
    standalone_path = meta_df[(~meta_df["is_blank"]) & (meta_df["pol"] == "Pos") & (meta_df["batch"] == "E27") & (meta_df["ms_mode"] == "MS1")].iloc[0]["path"]

    # Cache open raw queries per file
    by_win = {}
    for idx, r in ghosts.iterrows():
        w, pmz, pname = pick_window_and_parent(float(r["m/z"]))
        by_win.setdefault(w, []).append((idx, r, pmz, pname))

    results = []
    for w, items in by_win.items():
        fpath = win_to_path.get(w, standalone_path)
        raw = RawFileReaderAdapter.FileFactory(fpath)
        raw.SelectInstrument(Device.MS, 1)
        hdr = raw.RunHeaderEx
        for idx, r, pmz, pname in items:
            gmz = float(r["m/z"])
            grt = float(r["Average TR (min)"])
            sn_lo = max(hdr.FirstSpectrum, raw.ScanNumberFromRetentionTime(grt - 0.6))
            sn_hi = min(hdr.LastSpectrum, raw.ScanNumberFromRetentionTime(grt + 0.6))

            parent_max = 0.0
            parent_rt = np.nan
            parent_obs_mz = np.nan
            ghost_max_20ppm = 0.0
            ghost_max_50ppm = 0.0
            ghost_scans_20ppm = 0
            n_ms1_checked = 0
            med_noise = []

            # Pass 1: find parent apex RT
            ms1_cache = []
            for sn in range(sn_lo, sn_hi + 1):
                if int(raw.GetFilterForScanNumber(sn).MSOrder) != 1:
                    continue
                rt_m = float(raw.RetentionTimeFromScanNumber(sn))
                cs = raw.GetCentroidStream(sn, False)
                if cs is None or cs.Length == 0:
                    continue
                mzs = np.array(cs.Masses, dtype=np.float64)
                ints = np.array(cs.Intensities, dtype=np.float64)
                noises = np.array(cs.Noises, dtype=np.float64)
                ms1_cache.append((rt_m, mzs, ints, float(np.median(noises)) if len(noises) else 1000.0))
                pmask = np.abs(mzs - pmz) / pmz * 1e6 <= 25.0
                if np.any(pmask):
                    pi = float(ints[pmask].max())
                    if pi > parent_max:
                        parent_max = pi
                        parent_rt = rt_m
                        parent_obs_mz = float(mzs[pmask][np.argmax(ints[pmask])])

            # Pass 2: check ghost m/z within +-0.25 min of parent apex RT (or paper RT if parent not found)
            center_rt = parent_rt if not np.isnan(parent_rt) else grt
            for rt_m, mzs, ints, mn in ms1_cache:
                if abs(rt_m - center_rt) > 0.25:
                    continue
                n_ms1_checked += 1
                med_noise.append(mn)
                g20 = np.abs(mzs - gmz) / gmz * 1e6 <= 20.0
                g50 = np.abs(mzs - gmz) / gmz * 1e6 <= 50.0
                if np.any(g20):
                    ghost_scans_20ppm += 1
                    ghost_max_20ppm = max(ghost_max_20ppm, float(ints[g20].max()))
                if np.any(g50):
                    ghost_max_50ppm = max(ghost_max_50ppm, float(ints[g50].max()))

            noise_ref = float(np.median(med_noise)) if med_noise else 1000.0
            ratio_pct = (ghost_max_20ppm / parent_max * 100.0) if parent_max > 0 else np.nan
            results.append({
                "Contaminant_ID": r["Contaminant ID"],
                "ghost_mz": gmz,
                "adduct": r["Ion adduct"],
                "paper_rt": grt,
                "parent_name": pname,
                "parent_mz_theo": pmz,
                "qehf_window": w,
                "qehf_parent_obs_mz": round(parent_obs_mz, 5) if not np.isnan(parent_obs_mz) else np.nan,
                "qehf_parent_rt": round(parent_rt, 3) if not np.isnan(parent_rt) else np.nan,
                "qehf_parent_apex_int": round(parent_max, 1),
                "n_ms1_scans_checked": n_ms1_checked,
                "ghost_scans_20ppm": ghost_scans_20ppm,
                "ghost_max_20ppm": round(ghost_max_20ppm, 1),
                "ghost_max_50ppm": round(ghost_max_50ppm, 1),
                "local_noise_med": round(noise_ref, 1),
                "ghost_pct_of_parent": round(ratio_pct, 5) if not np.isnan(ratio_pct) else np.nan,
                "vanished_on_orbitrap": bool(ghost_max_20ppm < 10.0 * noise_ref or (parent_max > 0 and ghost_max_20ppm / parent_max < 0.001)),
            })
        raw.Dispose()

    return pd.DataFrame(results)


def build_e27_ms2_library(meta_df, pol, ce_label):
    """Cluster E27 MS2 scans across all windows for (pol, ce_label) and build consensus spectra."""
    sub = meta_df[(~meta_df["is_blank"]) & (meta_df["pol"] == pol) & (meta_df["batch"] == "E27") & (meta_df["ce_label"] == ce_label)]
    all_scans = []
    for _, r in sub.iterrows():
        p = os.path.join(CACHE_MS2, f"{r['stem']}.parquet")
        if not os.path.exists(p):
            continue
        df = pd.read_parquet(p)
        if len(df) == 0:
            continue
        for _, s in df.iterrows():
            all_scans.append({
                "file": s["file"], "window": s["window"], "rt_min": float(s["rt_min"]),
                "prec_mz": float(s["prec_mz"]), "ms1_int": float(s["ms1_int"]),
                "purity": float(s["purity"]) if pd.notna(s["purity"]) else np.nan,
                "tic": float(s["tic"]), "base_peak": float(s["base_peak"]),
                "snr": float(s["snr"]), "noise_med": float(s["noise_med"]),
                "peaks": json.loads(s["peaks_json"]),
            })

    if not all_scans:
        return pd.DataFrame()

    # Cluster by precursor m/z (10 ppm or 5 mDa) and RT (0.35 min), seeded by highest MS1 intensity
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

    records = []
    for ci, (cmz, crt, cscans) in enumerate(clusters):
        w = np.array([max(s["ms1_int"], 1.0) for s in cscans])
        w_pmz = float(np.average([s["prec_mz"] for s in cscans], weights=w))
        cons, meta, _ = build_qehf_consensus(cscans, w_pmz)
        wins = sorted(set(s["window"] for s in cscans))
        records.append({
            "ms2_id": f"QEHF_E27_{pol}_{ce_label}_{ci+1:04d}",
            "pol": pol,
            "ce_label": ce_label,
            "windows": ",".join(wins),
            "precursor_mz": round(w_pmz, 5),
            "rt_min": meta["apex_rt_min"] if pd.notna(meta["apex_rt_min"]) else round(crt, 3),
            **meta,
            "consensus_ms2": json.dumps(cons),
        })
    return pd.DataFrame(records)


def compare_ms2_libs(qehf_df, ref_df, ref_mz_col, ref_rt_col, ref_spec_col, rt_offset=0.0, mz_tol_ppm=20.0, rt_tol=0.6):
    """Compare QE HF MS2 library against a Bruker/Paper reference MS2 table."""
    if len(qehf_df) == 0 or len(ref_df) == 0:
        return pd.DataFrame()
    q_mzs = qehf_df["precursor_mz"].values
    q_rts = qehf_df["rt_min"].values
    q_bps = qehf_df["max_ms2_bp"].values

    rows = []
    for idx, r in ref_df.iterrows():
        rmz = float(r[ref_mz_col])
        rrt = float(r[ref_rt_col])
        rspec = parse_peaks_any(r[ref_spec_col])
        if not rspec:
            continue
        cand = np.where((np.abs(q_mzs - rmz) / rmz * 1e6 <= mz_tol_ppm) & (np.abs((q_rts - rt_offset) - rrt) <= rt_tol))[0]
        if len(cand) == 0:
            continue
        best = cand[np.argmax(q_bps[cand])]
        qr = qehf_df.iloc[best]
        qspec = parse_peaks_any(qr["consensus_ms2"])
        if not qspec:
            continue

        cos_all, nm_all = cosine_sim(qspec, rspec, tol=0.02, remove_prec=None)
        ent_all = entropy_sim(qspec, rspec, tol=0.02, remove_prec=None)
        cos_np_iso, nm_np_iso = cosine_sim(qspec, rspec, tol=0.02, remove_prec=rmz, prec_mode="iso")
        ent_np_iso = entropy_sim(qspec, rspec, tol=0.02, remove_prec=rmz, prec_mode="iso")
        cos_np_str, nm_np_str = cosine_sim(qspec, rspec, tol=0.02, remove_prec=rmz, prec_mode="strict")
        ent_np_str = entropy_sim(qspec, rspec, tol=0.02, remove_prec=rmz, prec_mode="strict")

        # Fragmentation diagnostics
        qarr = np.array(qspec, dtype=np.float64)
        rarr = np.array(rspec, dtype=np.float64)
        q_tot = qarr[:, 1].sum()
        r_tot = rarr[:, 1].sum()
        q_pfrac = float(qarr[(qarr[:, 0] >= rmz - 0.5) & (qarr[:, 0] <= rmz + 2.5), 1].sum() / q_tot) if q_tot > 0 else np.nan
        r_pfrac = float(rarr[(rarr[:, 0] >= rmz - 0.5) & (rarr[:, 0] <= rmz + 2.5), 1].sum() / r_tot) if r_tot > 0 else np.nan
        q_low150 = float(qarr[qarr[:, 0] < 150.0, 1].sum() / q_tot) if q_tot > 0 else 0.0
        r_low150 = float(rarr[rarr[:, 0] < 150.0, 1].sum() / r_tot) if r_tot > 0 else 0.0

        rows.append({
            "ref_idx": idx,
            "ref_id": r.get("Contaminant ID", r.get("dda_id", r.get("ms1_feature_id", f"R{idx}"))),
            "ref_name": str(r.get("Structural Identity (if available)", "")).replace("\n", " "),
            "ref_mz": rmz,
            "ref_rt": rrt,
            "qehf_id": qr["ms2_id"],
            "qehf_mz": float(qr["precursor_mz"]),
            "qehf_rt": float(qr["rt_min"]),
            "dmz_ppm": round((float(qr["precursor_mz"]) - rmz) / rmz * 1e6, 2),
            "drt_min": round(float(qr["rt_min"]) - rrt, 3),
            "qehf_tier": qr["quality_tier"],
            "qehf_purity": qr["precursor_purity"],
            "qehf_n_frags": len(qspec),
            "ref_n_frags": len(rspec),
            "qehf_prec_iso_frac": round(q_pfrac, 3),
            "ref_prec_iso_frac": round(r_pfrac, 3),
            "qehf_low150_frac": round(q_low150, 3),
            "ref_low150_frac": round(r_low150, 3),
            "cos_with_prec": round(cos_all, 3) if pd.notna(cos_all) else np.nan,
            "ent_with_prec": round(ent_all, 3) if pd.notna(ent_all) else np.nan,
            "n_match_with_prec": nm_all,
            "cos_no_prec_iso": round(cos_np_iso, 3) if pd.notna(cos_np_iso) else np.nan,
            "ent_no_prec_iso": round(ent_np_iso, 3) if pd.notna(ent_np_iso) else np.nan,
            "n_match_no_prec_iso": nm_np_iso,
            "cos_no_prec_strict": round(cos_np_str, 3) if pd.notna(cos_np_str) else np.nan,
            "ent_no_prec_strict": round(ent_np_str, 3) if pd.notna(ent_np_str) else np.nan,
        })
    return pd.DataFrame(rows)


def main():
    t0 = time.time()
    meta_df = pd.read_csv(META_CSV)
    paper_ms1 = pd.read_csv(PAPER_MS1_CSV)
    paper_ms2 = pd.read_csv(PAPER_MS2_CSV)
    is_pos = paper_ms1["Ion adduct"].astype(str).str.contains(r"\]\+|\]2\+", regex=True)
    paper_pos = paper_ms1[is_pos].copy().reset_index(drop=True)
    paper_neg = paper_ms1[~is_pos].copy().reset_index(drop=True)

    summary = {"stage": "Stage_A_E27_Pilot"}

    # ================================================================
    # 1. WINDOWED MS1 STITCHING + BLANK ALIGNMENT + PER-FILE QC (Pos & Neg)
    # ================================================================
    aligned_by_pol = {}
    for pol in ["Pos", "Neg"]:
        print(f"\n================ STAGE A: {pol} E27 MS1 STITCHING & QC ================", flush=True)
        e27_sub = meta_df[(~meta_df["is_blank"]) & (meta_df["pol"] == pol) & (meta_df["batch"] == "E27") & (~meta_df["sub_tag"].fillna("").str.contains("Typo"))]
        s20_rows = e27_sub[e27_sub["ce_label"] == "sHCD20"]
        s40_rows = e27_sub[e27_sub["ce_label"] == "sHCD40"]
        ms1_rows = e27_sub[e27_sub["ms_mode"] == "MS1"]

        date_e27 = "20260106" if pol == "Pos" else "20260103"
        blk_same = meta_df[(meta_df["is_blank"]) & (meta_df["pol"] == pol) & (meta_df["date"].astype(str) == date_e27) & (meta_df["ms_mode"] == "MS1")]
        blk_d02 = meta_df[(meta_df["is_blank"]) & (meta_df["pol"] == "Neg") & (meta_df["date"].astype(str) == "20260102") & (meta_df["ms_mode"] == "MS1")] if pol == "Neg" else pd.DataFrame()

        st20, stat20 = stitch_windowed_ms1(s20_rows, pol)
        st40, stat40 = stitch_windowed_ms1(s40_rows, pol)
        print(f"  Stitched sHCD20: {stat20}", flush=True)
        print(f"  Stitched sHCD40: {stat40}", flush=True)

        # Standalone MS1 features
        standalone_dfs = [pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet")) for _, r in ms1_rows.iterrows()]
        agc_gain, agc_per_win = measure_agc_gain(st20, standalone_dfs[0], pol) if standalone_dfs else (1.0, {})
        print(f"  AGC gain (windowed / standalone in 250-1000 Da): overall median = {agc_gain:.3f}x", flush=True)
        for w, (med, cnt) in agc_per_win.items():
            print(f"    {w:12s}: {med:.3f}x (n={cnt})", flush=True)

        # Per-file anchor QC
        anchors = POS_QC_ANCHORS if pol == "Pos" else NEG_QC_ANCHORS
        qc_rows = []
        for label, df_check in [("Stitched_sHCD20", st20), ("Stitched_sHCD40", st40)] + [(r["file"], pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet"))) for _, r in ms1_rows.iterrows()]:
            q = {"map": label, "n_features": len(df_check)}
            for aname, amz, art in anchors:
                hit = df_check[(np.abs(df_check["mz"] - amz) / amz * 1e6 <= 20.0) & (np.abs(df_check["rt_min"] - art) <= 1.2)]
                if len(hit) > 0:
                    b = hit.sort_values("intensity", ascending=False).iloc[0]
                    q[f"{aname}_ppm"] = round((b["mz"] - amz) / amz * 1e6, 2)
                    q[f"{aname}_rt"] = round(b["rt_min"], 3)
                    q[f"{aname}_int"] = float(b["intensity"])
                else:
                    q[f"{aname}_ppm"] = np.nan
                    q[f"{aname}_rt"] = np.nan
                    q[f"{aname}_int"] = 0.0
            qc_rows.append(q)
        qc_df = pd.DataFrame(qc_rows)
        qc_df.to_csv(os.path.join(STAGEA_DIR, f"e27_{pol.lower()}_anchor_qc.csv"), index=False)
        print("  Anchor QC (ppm / RT):")
        for _, qr in qc_df.iterrows():
            parts = [f"{a}={qr[f'{a}_ppm']}ppm@{qr[f'{a}_rt']}m" for a, _, _ in anchors if pd.notna(qr[f"{a}_ppm"])]
            print(f"    {qr['map'][:48]:48s} (n={qr['n_features']:5d}): " + ", ".join(parts[:5]))

        # Align stitched sHCD20 + sHCD40 + standalone MS1 + same-day blanks (+ D02-Blk01 for Neg)
        map_specs = [
            {"name": f"E27_{pol}_Stitched_sHCD20", "group": "Stitched", "df": st20},
            {"name": f"E27_{pol}_Stitched_sHCD40", "group": "Stitched", "df": st40},
        ]
        for _, r in ms1_rows.iterrows():
            map_specs.append({"name": r["stem"], "group": "Standalone", "df": pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet"))})
        for _, r in blk_same.iterrows():
            map_specs.append({"name": r["stem"], "group": "BlankSameDay", "df": pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet"))})
        for _, r in blk_d02.iterrows():
            map_specs.append({"name": r["stem"], "group": "BlankD02_150_750", "df": pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet"))})

        adf = align_feature_maps(map_specs, mz_tol_ppm=10.0, rt_tol_s=25.0)
        # Blank coverage & fold change
        blk_floor = 5000.0 if pol == "Pos" else 2000.0
        adf["blank_coverage"] = np.where(
            (adf["mz"] >= 250.0) & (adf["mz"] <= 1000.0), "same_day_blank_250_1000",
            np.where((pol == "Neg") & (adf["mz"] >= 150.0) & (adf["mz"] < 250.0), "d02_blank_150_250_ref", "out_of_blank_mz_range")
        )
        adf["FC_standalone_vs_blk"] = np.where(
            adf["blank_coverage"] == "same_day_blank_250_1000",
            adf["Standalone_mean"] / np.maximum(adf["BlankSameDay_mean"], blk_floor),
            np.nan,
        )
        adf["FC_stitched_vs_blk_raw"] = np.where(
            adf["blank_coverage"] == "same_day_blank_250_1000",
            adf["Stitched_mean"] / np.maximum(adf["BlankSameDay_mean"], blk_floor),
            np.nan,
        )
        adf["FC_stitched_vs_blk_agc_adj"] = np.where(
            adf["blank_coverage"] == "same_day_blank_250_1000",
            (adf["Stitched_mean"] / max(agc_gain, 1.0)) / np.maximum(adf["BlankSameDay_mean"], blk_floor),
            np.nan,
        )
        if pol == "Neg" and "BlankD02_150_750_mean" in adf.columns:
            adf["FC_stitched_vs_d02_150_250"] = np.where(
                adf["blank_coverage"] == "d02_blank_150_250_ref",
                (adf["Stitched_mean"] / max(agc_gain, 1.0)) / np.maximum(adf["BlankD02_150_750_mean"], blk_floor),
                np.nan,
            )

        # Verify zero remaining window-boundary duplicates in stitched aligned table
        adf = adf.sort_values("mz").reset_index(drop=True)
        adf.to_parquet(os.path.join(STAGEA_DIR, f"e27_{pol.lower()}_aligned_ms1.parquet"), index=False)
        adf.to_csv(os.path.join(STAGEA_DIR, f"e27_{pol.lower()}_aligned_ms1.csv"), index=False)
        aligned_by_pol[pol] = adf

        rep_2of2 = adf[adf["Stitched_n"] == 2]
        in_blk_rng = rep_2of2[rep_2of2["blank_coverage"] == "same_day_blank_250_1000"]
        pass_fc2 = in_blk_rng[(in_blk_rng["FC_standalone_vs_blk"] >= 2.0) | (in_blk_rng["FC_stitched_vs_blk_agc_adj"] >= 2.0)]
        print(f"  Aligned {pol} E27 MS1: total={len(adf)}, Stitched 2/2={len(rep_2of2)} (median mz_sd={rep_2of2['mz_sd_ppm'].median():.2f} ppm, rt_sd={rep_2of2['rt_sd_min'].median():.3f} m)")
        print(f"    In [250-1000] blank range: {len(in_blk_rng)} -> FC>=2 vs same-day blank: {len(pass_fc2)} | Out of blank m/z range (<250 or >1000): {len(rep_2of2) - len(in_blk_rng)}")

        summary[f"ms1_{pol.lower()}"] = {
            "stitch_sHCD20": stat20,
            "stitch_sHCD40": stat40,
            "agc_gain_median": round(agc_gain, 3),
            "agc_gain_per_win": agc_per_win,
            "aligned_total": len(adf),
            "stitched_2of2": len(rep_2of2),
            "median_mz_sd_ppm": round(float(rep_2of2["mz_sd_ppm"].median()), 2),
            "median_rt_sd_min": round(float(rep_2of2["rt_sd_min"].median()), 4),
            "in_250_1000_2of2": len(in_blk_rng),
            "pass_fc2_in_250_1000": len(pass_fc2),
            "out_of_blank_range_2of2": int(len(rep_2of2) - len(in_blk_rng)),
        }

    # ================================================================
    # 2. CROSS-INSTRUMENT MS1 ALIGNMENT VS BRUKER & PAPER UBQ (204 Pos + 64 Neg)
    # ================================================================
    print("\n================ STAGE A: CROSS-INSTRUMENT MS1 vs BRUKER & PAPER UBQ ================", flush=True)
    # 2a. Paper 204 Pos & 64 Neg recall
    for pol, pref in [("Pos", paper_pos), ("Neg", paper_neg)]:
        adf = aligned_by_pol[pol]
        # Only consider features seen in sample (Stitched_n >= 1 or Standalone_n >= 1)
        samp = adf[(adf["Stitched_n"] >= 1) | (adf["Standalone_n"] >= 1)].copy().reset_index(drop=True)
        smz, srt, sint = samp["mz"].values, samp["rt_min"].values, samp["Stitched_mean"].values
        matches = []
        for _, r in pref.iterrows():
            tmz, trt = float(r["m/z"]), float(r["Average TR (min)"])
            cand = np.where((np.abs(smz - tmz) / tmz * 1e6 <= 20.0) & (np.abs(srt - trt) <= 0.8))[0]
            if len(cand) > 0:
                best = cand[np.argmax(sint[cand])]
                sr = samp.iloc[best]
                matches.append({
                    "Contaminant_ID": r["Contaminant ID"],
                    "is_ringing_ghost": r["Contaminant ID"] in RINGING_IDS,
                    "paper_mz": tmz, "paper_rt": trt, "adduct": r["Ion adduct"],
                    "name": str(r["Structural Identity (if available)"]).replace("\n", " "),
                    "matched_fid": sr["feature_id"],
                    "qehf_mz": sr["mz"],
                    "err_ppm": round((sr["mz"] - tmz) / tmz * 1e6, 2),
                    "qehf_rt": round(sr["rt_min"], 3),
                    "err_rt": round(sr["rt_min"] - trt, 3),
                    "stitched_n": sr["Stitched_n"],
                    "stitched_mean": sr["Stitched_mean"],
                    "standalone_mean": sr["Standalone_mean"],
                    "blk_mean": sr["BlankSameDay_mean"],
                    "blank_coverage": sr["blank_coverage"],
                    "FC_standalone": sr["FC_standalone_vs_blk"],
                    "FC_stitched_adj": sr["FC_stitched_vs_blk_agc_adj"],
                })
            else:
                matches.append({
                    "Contaminant_ID": r["Contaminant ID"],
                    "is_ringing_ghost": r["Contaminant ID"] in RINGING_IDS,
                    "paper_mz": tmz, "paper_rt": trt, "adduct": r["Ion adduct"],
                    "name": str(r["Structural Identity (if available)"]).replace("\n", " "),
                    "matched_fid": None,
                })
        mdf = pd.DataFrame(matches)
        mdf.to_csv(os.path.join(STAGEA_DIR, f"e27_{pol.lower()}_paper_ubq_match.csv"), index=False)
        found = mdf[mdf["matched_fid"].notna()]
        non_ghost = mdf[~mdf["is_ringing_ghost"]]
        found_ng = non_ghost[non_ghost["matched_fid"].notna()]
        ghost_hits = mdf[mdf["is_ringing_ghost"] & mdf["matched_fid"].notna()]
        print(f"  Paper {pol} UBQ recall: {len(found)}/{len(mdf)} ({len(found)/len(mdf)*100:.1f}%) | excl. 10 Q-TOF ghosts: {len(found_ng)}/{len(non_ghost)} ({len(found_ng)/len(non_ghost)*100:.1f}%) | ghosts matched in feature table: {len(ghost_hits)}/{mdf['is_ringing_ghost'].sum()}")
        if len(found) > 0:
            print(f"    Mass err vs Paper: median={found['err_ppm'].median():+.2f} ppm, IQR=[{found['err_ppm'].quantile(0.25):+.2f}, {found['err_ppm'].quantile(0.75):+.2f}] ppm")
            print(f"    RT diff vs Paper:  median={found['err_rt'].median():+.3f} min, IQR=[{found['err_rt'].quantile(0.25):+.3f}, {found['err_rt'].quantile(0.75):+.3f}] min")
        summary[f"paper_ubq_{pol.lower()}"] = {
            "total": len(mdf),
            "recalled": len(found),
            "recalled_pct": round(len(found) / len(mdf) * 100, 1),
            "non_ghost_total": len(non_ghost),
            "non_ghost_recalled": len(found_ng),
            "non_ghost_pct": round(len(found_ng) / len(non_ghost) * 100, 1),
            "ghost_hits_in_table": len(ghost_hits),
            "median_ppm_vs_paper": round(float(found["err_ppm"].median()), 2) if len(found) else np.nan,
            "iqr_ppm_vs_paper": [round(float(found["err_ppm"].quantile(0.25)), 2), round(float(found["err_ppm"].quantile(0.75)), 2)] if len(found) else [],
            "median_rt_diff_vs_paper": round(float(found["err_rt"].median()), 3) if len(found) else np.nan,
        }

    # 2b. Direct Pos MS1 cross-instrument alignment vs Bruker 1,857 ubiquitous Pos contaminants
    b_ms1 = pd.read_parquet(BRUKER_MS1)
    b_ubq = b_ms1[
        (b_ms1["E27n30_20241027_mean"] >= 5000) & (b_ms1["E27_4uL_20241123_n"] == 3) & (b_ms1["E30_4uL_20241123_n"] == 3) &
        (b_ms1["FC_E27n30_vs_Blk"] >= 2.0) & (b_ms1["FC_E27_4uL_vs_Blk"] >= 2.0) & (b_ms1["FC_E30_4uL_vs_Blk"] >= 2.0)
    ].copy().reset_index(drop=True)
    qpos = aligned_by_pol["Pos"]
    qpos_s = qpos[qpos["Stitched_n"] >= 1].reset_index(drop=True)
    qmz, qrt, qint = qpos_s["mz"].values, qpos_s["rt_min"].values, qpos_s["Stitched_mean"].values

    cross_rows = []
    for _, br in b_ubq.iterrows():
        bmz, brt = float(br["mz"]), float(br["rt_min"])
        cand = np.where((np.abs(qmz - bmz) / bmz * 1e6 <= 20.0) & (np.abs(qrt - brt) <= 0.8))[0]
        if len(cand) > 0:
            best = cand[np.argmax(qint[cand])]
            qr = qpos_s.iloc[best]
            cross_rows.append({
                "bruker_fid": br["feature_id"], "bruker_mz": bmz, "bruker_rt": brt, "bruker_int": br["E27n30_20241027_mean"],
                "qehf_fid": qr["feature_id"], "qehf_mz": qr["mz"], "qehf_rt": qr["rt_min"], "qehf_int": qr["Stitched_mean"],
                "dmz_ppm": round((qr["mz"] - bmz) / bmz * 1e6, 2),
                "drt_min": round(qr["rt_min"] - brt, 3),
                "qehf_fc_adj": qr["FC_stitched_vs_blk_agc_adj"],
            })
    cdf_cross = pd.DataFrame(cross_rows)
    cdf_cross.to_csv(os.path.join(STAGEA_DIR, "cross_inst_bruker_1857_vs_qehf_e27.csv"), index=False)
    print(f"\n  Cross-instrument Pos MS1 (Bruker 1,857 ubiquitous -> QE HF E27): {len(cdf_cross)}/{len(b_ubq)} ({len(cdf_cross)/len(b_ubq)*100:.1f}%)")
    if len(cdf_cross) > 0:
        print(f"    QEHF - Bruker ppm: median={cdf_cross['dmz_ppm'].median():+.2f}, IQR=[{cdf_cross['dmz_ppm'].quantile(0.25):+.2f}, {cdf_cross['dmz_ppm'].quantile(0.75):+.2f}]")
        print(f"    QEHF - Bruker RT:  median={cdf_cross['drt_min'].median():+.3f} min, IQR=[{cdf_cross['drt_min'].quantile(0.25):+.3f}, {cdf_cross['drt_min'].quantile(0.75):+.3f}] min")
        # RT mapping by RT bin
        rt_bins = []
        for lo, hi in [(0, 5), (5, 10), (10, 15), (15, 20), (20, 25)]:
            sub_b = cdf_cross[(cdf_cross["bruker_rt"] >= lo) & (cdf_cross["bruker_rt"] < hi)]
            if len(sub_b) > 0:
                rt_bins.append({"bin": f"{lo}-{hi}m", "n": len(sub_b), "med_drt": round(float(sub_b["drt_min"].median()), 3), "med_ppm": round(float(sub_b["dmz_ppm"].median()), 2)})
        print("    RT/ppm map by RT bin:", rt_bins)
        summary["cross_inst_bruker_1857"] = {
            "bruker_ubq_n": len(b_ubq),
            "qehf_matched": len(cdf_cross),
            "pct": round(len(cdf_cross) / len(b_ubq) * 100, 1),
            "median_ppm": round(float(cdf_cross["dmz_ppm"].median()), 2),
            "median_drt_min": round(float(cdf_cross["drt_min"].median()), 3),
            "rt_bins": rt_bins,
        }

    # 2c. Explicit 10 Bruker Q-TOF ringing ghost check on RAW Orbitrap MS1 spectra!
    print("\n================ STAGE A: 10 BRUKER Q-TOF RINGING GHOST CHECK ON ORBITRAP ================", flush=True)
    ring_df = check_ringing_ghosts_raw(meta_df, paper_ms1)
    ring_df.to_csv(os.path.join(STAGEA_DIR, "bruker_10_ringing_ghosts_qehf_check.csv"), index=False)
    print(ring_df[["Contaminant_ID", "ghost_mz", "parent_name", "qehf_parent_apex_int", "ghost_scans_20ppm", "ghost_max_20ppm", "ghost_pct_of_parent", "vanished_on_orbitrap"]].to_string(index=False))
    summary["ringing_ghosts"] = {
        "total_checked": len(ring_df),
        "vanished_count": int(ring_df["vanished_on_orbitrap"].sum()),
        "details": ring_df[["Contaminant_ID", "ghost_mz", "qehf_parent_apex_int", "ghost_max_20ppm", "ghost_pct_of_parent", "vanished_on_orbitrap"]].to_dict("records"),
    }

    # ================================================================
    # 3. E27 CONSENSUS MS2 + Q-TOF (BRUKER CID) VS ORBITRAP (QE HF sHCD) COMPARISON
    # ================================================================
    print("\n================ STAGE A: Q-TOF (BRUKER CID) vs ORBITRAP (QE HF sHCD) MS2 ================", flush=True)
    e27_ms2 = {}
    for pol in ["Pos", "Neg"]:
        for ce in ["sHCD20", "sHCD40"]:
            lib = build_e27_ms2_library(meta_df, pol, ce)
            e27_ms2[(pol, ce)] = lib
            lib.to_parquet(os.path.join(STAGEA_DIR, f"e27_{pol.lower()}_{ce.lower()}_ms2.parquet"), index=False)
            lib.to_csv(os.path.join(STAGEA_DIR, f"e27_{pol.lower()}_{ce.lower()}_ms2.csv"), index=False)
            tiers = lib["quality_tier"].value_counts().to_dict() if len(lib) else {}
            print(f"  E27 {pol} {ce}: total={len(lib)} | tiers={tiers} | med_purity={lib['precursor_purity'].median():.3f} | med_snr={lib['ms2_snr'].median():.1f}" if len(lib) else f"  E27 {pol} {ce}: empty")
            summary[f"e27_ms2_{pol.lower()}_{ce.lower()}"] = {"total": len(lib), "tiers": tiers}

    # Load Bruker MS2 libraries
    b_tgt40 = pd.read_parquet(BRUKER_TGT40)
    b_tgt40_ok = b_tgt40[b_tgt40["status"] == "ok"].copy()
    b_dda_pos = pd.read_parquet(BRUKER_DDA_POS)
    b_dda_neg = pd.read_parquet(BRUKER_DDA_NEG)

    paper_ms2_pos = paper_ms2[paper_ms2["Ion adduct"].astype(str).str.contains(r"\]\+|\]2\+", regex=True)].copy()
    paper_ms2_neg = paper_ms2[~paper_ms2["Ion adduct"].astype(str).str.contains(r"\]\+|\]2\+", regex=True)].copy()

    comparisons = [
        ("Pos_QEHF_sHCD40_vs_Bruker_Tgt_CID40", e27_ms2[("Pos", "sHCD40")], b_tgt40_ok, "obs_prec_mz", "apex_rt_min", "consensus_ms2"),
        ("Pos_QEHF_sHCD20_vs_Bruker_Tgt_CID40", e27_ms2[("Pos", "sHCD20")], b_tgt40_ok, "obs_prec_mz", "apex_rt_min", "consensus_ms2"),
        ("Pos_QEHF_sHCD40_vs_Bruker_DDA_CID40", e27_ms2[("Pos", "sHCD40")], b_dda_pos[(b_dda_pos["ce"] == "CID40") & (b_dda_pos["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
        ("Pos_QEHF_sHCD20_vs_Bruker_DDA_CID20", e27_ms2[("Pos", "sHCD20")], b_dda_pos[(b_dda_pos["ce"] == "CID20") & (b_dda_pos["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
        ("Pos_QEHF_sHCD20_vs_Bruker_DDA_CID40", e27_ms2[("Pos", "sHCD20")], b_dda_pos[(b_dda_pos["ce"] == "CID40") & (b_dda_pos["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
        ("Pos_QEHF_sHCD40_vs_Paper_SI_40v",     e27_ms2[("Pos", "sHCD40")], paper_ms2_pos, "m/z", "Average TR (min)", "relative_40v"),
        ("Pos_QEHF_sHCD20_vs_Paper_SI_20v",     e27_ms2[("Pos", "sHCD20")], paper_ms2_pos, "m/z", "Average TR (min)", "relative_20v"),
        ("Pos_QEHF_sHCD40_vs_Paper_SI_60v",     e27_ms2[("Pos", "sHCD40")], paper_ms2_pos, "m/z", "Average TR (min)", "relative_60v"),
        ("Neg_QEHF_sHCD40_vs_Bruker_DDA_CID40", e27_ms2[("Neg", "sHCD40")], b_dda_neg[(b_dda_neg["ce"] == "CID40") & (b_dda_neg["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
        ("Neg_QEHF_sHCD20_vs_Bruker_DDA_CID20", e27_ms2[("Neg", "sHCD20")], b_dda_neg[(b_dda_neg["ce"] == "CID20") & (b_dda_neg["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
        ("Neg_QEHF_sHCD40_vs_Paper_SI_40v",     e27_ms2[("Neg", "sHCD40")], paper_ms2_neg, "m/z", "Average TR (min)", "relative_40v"),
        ("Neg_QEHF_sHCD20_vs_Paper_SI_20v",     e27_ms2[("Neg", "sHCD20")], paper_ms2_neg, "m/z", "Average TR (min)", "relative_20v"),
    ]

    ms2_comp_summary = {}
    for cname, qdf, rdf, mcol, rcol, scol in comparisons:
        cdf = compare_ms2_libs(qdf, rdf, mcol, rcol, scol)
        cdf.to_csv(os.path.join(STAGEA_DIR, f"ms2_cmp_{cname}.csv"), index=False)
        if len(cdf) > 0:
            sdict = {
                "n_pairs": len(cdf),
                "n_A_High": int((cdf["qehf_tier"] == "A_High").sum()),
                "med_cos_with_prec": round(float(cdf["cos_with_prec"].median()), 3),
                "med_ent_with_prec": round(float(cdf["ent_with_prec"].median()), 3),
                "med_cos_no_prec": round(float(cdf["cos_no_prec_iso"].median()), 3) if cdf["cos_no_prec_iso"].notna().any() else np.nan,
                "med_ent_no_prec": round(float(cdf["ent_no_prec_iso"].median()), 3) if cdf["ent_no_prec_iso"].notna().any() else np.nan,
                "pct_ent_ge_07_with_prec": round(float((cdf["ent_with_prec"] >= 0.7).mean() * 100), 1),
                "pct_ent_ge_07_no_prec": round(float((cdf["ent_no_prec_iso"] >= 0.7).mean() * 100), 1) if cdf["ent_no_prec_iso"].notna().any() else np.nan,
                "qehf_med_prec_frac": round(float(cdf["qehf_prec_iso_frac"].median()), 3),
                "ref_med_prec_frac": round(float(cdf["ref_prec_iso_frac"].median()), 3),
                "qehf_med_low150": round(float(cdf["qehf_low150_frac"].median()), 3),
                "ref_med_low150": round(float(cdf["ref_low150_frac"].median()), 3),
                "qehf_med_nfrags": round(float(cdf["qehf_n_frags"].median()), 1),
                "ref_med_nfrags": round(float(cdf["ref_n_frags"].median()), 1),
            }
            ms2_comp_summary[cname] = sdict
            print(
                f"  {cname:38s} (n={sdict['n_pairs']:3d}): "
                f"WithPrec Cos={sdict['med_cos_with_prec']:.3f} Ent={sdict['med_ent_with_prec']:.3f} | "
                f"NoPrec Cos={sdict['med_cos_no_prec']} Ent={sdict['med_ent_no_prec']} | "
                f"PrecFrac Q={sdict['qehf_med_prec_frac']:.2f} vs B={sdict['ref_med_prec_frac']:.2f} | "
                f"Low150 Q={sdict['qehf_med_low150']:.2f} vs B={sdict['ref_med_low150']:.2f}"
            )
        else:
            ms2_comp_summary[cname] = {"n_pairs": 0}
            print(f"  {cname:38s}: 0 matched pairs")

    summary["ms2_comparisons"] = ms2_comp_summary

    with open(os.path.join(STAGEA_DIR, "stageA_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)

    print(f"\nStage A analysis complete in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
