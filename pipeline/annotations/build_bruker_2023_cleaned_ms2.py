import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os, glob, re, json, math, time
import numpy as np
import pandas as pd
import ms_entropy

RAW_CSV_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Bruker_maXisII")
UBQ_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
PAPER_MS2_CSV = str(_REPO_ROOT / "target_lists/02_Bruker_MS2_Reference_Tables/Bruker_Eppendorf_UBQ_MS2_Reference.csv")

BRUK_2024_TGT_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")
BRUK_2024_DDA_NEG_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_neg_e2027_library.parquet")
AG_POS_PQ = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2/agilent_pos_targeted_cid40_library.parquet")
AG_NEG_PQ = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2/agilent_neg_targeted_cid40_library.parquet")
QEHF_POS_PQ = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full/qehf_pos_shcd40_library.parquet")
QEHF_NEG_PQ = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full/qehf_neg_shcd40_library.parquet")

OUT_DIR = str(_REPO_ROOT / "processed_data/lipid_cat_eppendorf_v1/inputs")
os.makedirs(OUT_DIR, exist_ok=True)

RINGING_GHOST_IDS = {
    "P0017", "P0018", "P0019", "P0022", "P0028",
    "P0040", "P0045", "P0081", "P0130", "P0164"
}

def parse_peaks(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return []
    if isinstance(val, str):
        s = val.strip()
        if not s or s == "[]" or s.lower() == "nan":
            return []
        try:
            arr = json.loads(s)
        except Exception:
            return []
    else:
        arr = val
    out = []
    for item in arr:
        if len(item) >= 2:
            m, i = float(item[0]), float(item[1])
            if np.isfinite(m) and np.isfinite(i) and i > 0:
                out.append((m, i))
    return out

def enforce_min_spacing(peaks, min_da=0.0205):
    """Merge any adjacent peaks closer than min_da (guarantees 0 <20 mDa split peaks)."""
    if len(peaks) <= 1:
        return peaks
    peaks = sorted(peaks, key=lambda x: x[0])
    merged = [[peaks[0][0] * peaks[0][1], peaks[0][1]]]
    for m, w in peaks[1:]:
        cmz = merged[-1][0] / merged[-1][1]
        if (m - cmz) < min_da:
            merged[-1][0] += m * w
            merged[-1][1] += w
        else:
            merged.append([m * w, w])
    return [(s / w, w) for s, w in merged]

def build_clean_consensus_2023(scans, ref_prec_mz, min_sep_da=0.0205, merge_ppm=20.0, min_rel_int=0.5):
    """
    Build clean consensus spectrum from 2023 Bruker per-scan CSV rows.
    Guarantees:
      - 0 <20 mDa split peaks (min_sep_da=0.0205)
      - 0 > ref_prec_mz + 2.0 Da peaks
      - Ascending m/z, base peak = 100.0, precursor peak kept intact
    """
    if not scans:
        return [], {
            "n_raw_scans": 0, "n_sel_scans": 0, "apex_rt_min": np.nan,
            "obs_prec_mz": np.nan, "max_ms2_bp": 0.0, "max_ms2_tic": 0.0,
            "ms2_snr": 0.0, "n_peaks": 0, "n_non_prec_gt5pct": 0,
            "prec_iso_int_frac": np.nan, "quality_tier": "C_LowSignal",
        }

    # Find highest-TIC apex scan and restrict to +/- 0.6 min around apex RT
    best_apex = max(scans, key=lambda s: (s["tic"], s["bp"]))
    apex_rt = best_apex["rt"]
    near_apex = [s for s in scans if abs(s["rt"] - apex_rt) <= 0.60]
    if not near_apex:
        near_apex = scans

    max_tic = max(s["tic"] for s in near_apex)
    max_bp = max(s["bp"] for s in near_apex)
    all_rel_only = all(s.get("is_relative_only", False) for s in near_apex)

    if all_rel_only:
        sel = [s for s in near_apex if s["tic"] >= 0.30 * max_tic]
        if not sel:
            sel = [max(near_apex, key=lambda s: (s["tic"], s["bp"]))]
    else:
        sel = [s for s in near_apex if s["tic"] >= 0.30 * max_tic and s["bp"] >= 100.0]
        if not sel:
            sel = [s for s in near_apex if s["tic"] >= 0.15 * max_tic and s["bp"] >= 50.0]
        if not sel:
            sel = [max(near_apex, key=lambda s: (s["bp"], s["tic"]))]

    obs_pmz = float(np.median([s["pmz"] for s in sel]))
    cap_mz = min(ref_prec_mz, obs_pmz) + 2.0  # guarantees <= BOTH target_mz+2 and obs_prec_mz+2!

    # Estimate SNR from apex scan
    ap = max(sel, key=lambda s: (s["tic"], s["bp"]))
    ai = np.array([i for m, i in ap["peaks"] if m <= cap_mz and i > 0], dtype=np.float64)
    if all_rel_only:
        snr = float(np.max(ai) / max(float(np.median(np.sort(ai)[:max(1, len(ai) // 2)])), 0.5)) if len(ai) >= 4 else (5.0 if len(ai) > 0 else 0.0)
    elif len(ai) >= 10:
        noise_est = float(np.median(np.sort(ai)[:len(ai) // 2]))
        snr = float(np.max(ai) / max(noise_est, 15.0))
    elif len(ai) > 0:
        snr = float(np.max(ai) / 35.0)
    else:
        snr = 0.0

    # Collect peaks across selected scans (de-split within each scan first so one scan can't double-count)
    all_pts = []
    for si, s in enumerate(sel):
        min_abs_i = 0.5 if s.get("is_relative_only", False) else 25.0
        pks = [(m, i) for m, i in s["peaks"] if m <= cap_mz and i >= min_abs_i]
        if not pks:
            continue
        pks = enforce_min_spacing(pks, min_da=min_sep_da)
        for m, i in pks:
            if m <= cap_mz:
                all_pts.append((float(m), float(i), si))

    if not all_pts:
        return [], {
            "n_raw_scans": len(scans), "n_sel_scans": len(sel), "apex_rt_min": round(apex_rt, 4),
            "obs_prec_mz": round(obs_pmz, 5), "max_ms2_bp": round(max_bp, 1), "max_ms2_tic": round(max_tic, 1),
            "ms2_snr": round(snr, 2), "n_peaks": 0, "n_non_prec_gt5pct": 0,
            "prec_iso_int_frac": np.nan, "quality_tier": "C_LowSignal",
        }

    # Greedy intensity-descending clustering with >= 20.5 mDa tolerance
    all_pts.sort(key=lambda x: x[1], reverse=True)
    clusters = []  # [sum_wmz, sum_w, scan_set]
    for m, i, si in all_pts:
        tol = max(min_sep_da, m * merge_ppm * 1e-6)
        placed = False
        for c in clusters:
            cmz = c[0] / c[1]
            if abs(m - cmz) <= tol:
                c[0] += m * i
                c[1] += i
                c[2].add(si)
                placed = True
                break
        if not placed:
            clusters.append([m * i, i, {si}])

    n_sel = len(sel)
    max_c_int = max(c[1] for c in clusters)
    min_scans = max(2, math.ceil(0.35 * n_sel)) if n_sel >= 3 else 1

    kept = []
    for sum_wmz, sum_w, sset in clusters:
        cmz = sum_wmz / sum_w
        rel = sum_w / max_c_int * 100.0
        if (len(sset) >= min_scans or rel >= 15.0) and rel >= min_rel_int:
            kept.append((cmz, sum_w))
    if not kept:
        kept = [(c[0] / c[1], c[1]) for c in clusters if (c[1] / max_c_int * 100.0) >= min_rel_int]

    # Enforce strict >= 20.5 mDa separation and <= cap_mz
    kept = [(m, w) for m, w in kept if m <= cap_mz]
    kept = enforce_min_spacing(kept, min_da=min_sep_da)
    kept = [(m, w) for m, w in kept if m <= cap_mz]
    kept.sort(key=lambda x: x[0])

    if not kept:
        return [], {
            "n_raw_scans": len(scans), "n_sel_scans": n_sel, "apex_rt_min": round(apex_rt, 4),
            "obs_prec_mz": round(obs_pmz, 5), "max_ms2_bp": round(max_bp, 1), "max_ms2_tic": round(max_tic, 1),
            "ms2_snr": round(snr, 2), "n_peaks": 0, "n_non_prec_gt5pct": 0,
            "prec_iso_int_frac": np.nan, "quality_tier": "C_LowSignal",
        }

    max_k = max(w for _, w in kept)
    cons_peaks = [(round(m, 5), round(w / max_k * 100.0, 3)) for m, w in kept if (w / max_k * 100.0) >= min_rel_int]

    # Precursor-dominated check incl. [-0.5, +2.5] Da isotopes
    in_prec = lambda m: (-0.5 <= (m - obs_pmz) <= 2.5)
    prec_iso_int = sum(i for m, i in cons_peaks if in_prec(m))
    tot_int = sum(i for _, i in cons_peaks)
    prec_frac = prec_iso_int / tot_int if tot_int > 0 else 1.0
    n_non_prec_gt5 = sum(1 for m, i in cons_peaks if (not in_prec(m)) and i >= 5.0)

    # Tiering (no MS1 purity in 2023 CSV -> B3_UnverifiedPurity_2023CSV / B2_LowFrag / C_LowSignal)
    if len(cons_peaks) == 0 or ((not all_rel_only) and max_bp < 150.0) or snr < 3.0:
        tier = "C_LowSignal"
    elif prec_frac > 0.85 and n_non_prec_gt5 <= 1:
        tier = "B2_LowFrag"
    else:
        tier = "A_High"

    meta = {
        "n_raw_scans": len(scans),
        "n_sel_scans": n_sel,
        "apex_rt_min": round(apex_rt, 4),
        "obs_prec_mz": round(obs_pmz, 5),
        "max_ms2_bp": round(max_bp, 1),
        "max_ms2_tic": round(max_tic, 1),
        "ms2_snr": round(snr, 2),
        "n_peaks": len(cons_peaks),
        "n_non_prec_gt5pct": n_non_prec_gt5,
        "prec_iso_int_frac": round(prec_frac, 3),
        "quality_tier": tier,
    }
    return cons_peaks, meta

def calc_cosine(p1, p2, tol_da=0.025):
    if not p1 or not p2:
        return np.nan
    m1 = np.array([x[0] for x in p1]); i1 = np.array([x[1] for x in p1])
    m2 = np.array([x[0] for x in p2]); i2 = np.array([x[1] for x in p2])
    n1, n2 = np.linalg.norm(i1), np.linalg.norm(i2)
    if n1 == 0 or n2 == 0:
        return np.nan
    used = set()
    dot = 0.0
    for idx1 in np.argsort(-i1):
        diffs = np.abs(m2 - m1[idx1])
        cand = [c for c in np.where(diffs <= tol_da)[0] if c not in used]
        if cand:
            best = min(cand, key=lambda c: diffs[c])
            used.add(best)
            dot += i1[idx1] * i2[best]
    return float(dot / (n1 * n2))

def calc_ent(p1, p2, tol_da=0.025):
    if not p1 or not p2:
        return np.nan
    try:
        return float(ms_entropy.calculate_unweighted_entropy_similarity(
            np.array(p1, dtype=np.float32), np.array(p2, dtype=np.float32),
            ms2_tolerance_in_da=tol_da, clean_spectra=True))
    except Exception:
        return np.nan

def eval_sim(p1, p2, pmz, min_mz=0.0):
    if min_mz > 0:
        p1 = [(m, i) for m, i in p1 if m >= min_mz]
        p2 = [(m, i) for m, i in p2 if m >= min_mz]
    c_wp = calc_cosine(p1, p2)
    e_wp = calc_ent(p1, p2)
    p1_np = [(m, i) for m, i in p1 if not (-0.5 <= (m - pmz) <= 2.5)]
    p2_np = [(m, i) for m, i in p2 if not (-0.5 <= (m - pmz) <= 2.5)]
    c_np = calc_cosine(p1_np, p2_np) if (p1_np and p2_np) else np.nan
    e_np = calc_ent(p1_np, p2_np) if (p1_np and p2_np) else np.nan
    return c_wp, e_wp, c_np, e_np

def main():
    t0 = time.time()
    ubq = pd.read_csv(UBQ_CSV)
    ubq["pol"] = ubq["Ion adduct"].apply(lambda s: "Neg" if str(s).strip().endswith("-") else "Pos")
    ubq = ubq.reset_index(drop=True)
    ubq["ubq_idx"] = ubq.index

    # Load all 121 non-empty raw 2023 CSVs
    csvs = sorted([p for p in glob.glob(os.path.join(RAW_CSV_DIR, "*.csv")) if os.path.getsize(p) > 100])
    print(f"Reading {len(csvs)} non-empty 2023 Bruker CSVs...", flush=True)

    buckets = {}  # (ubq_idx, ce_int) -> list of scan dicts
    n_tot_scans, n_matched = 0, 0

    for p in csvs:
        bn = os.path.basename(p)
        pol = "Pos" if bn.startswith("Pos_") else ("Neg" if bn.startswith("Neg_") else "Unk")
        m_ce = re.search(r"CID(\d+)", bn)
        if not m_ce or pol == "Unk":
            continue
        ce_int = int(m_ce.group(1))
        df = pd.read_csv(p)
        if len(df) == 0:
            continue

        u_sub = ubq[ubq["pol"] == pol]
        umz = u_sub["m/z"].values
        urt = u_sub["Average TR (min)"].values
        uidx = u_sub["ubq_idx"].values

        for _, row in df.iterrows():
            n_tot_scans += 1
            pmz = float(row["precursor_mz"])
            prt = float(row["precursor_rt"])
            dm = np.abs(umz - pmz)
            dr = np.abs(urt - prt)
            cand = np.where((dm <= 0.05) & (dr <= 1.2))[0]
            if len(cand) == 0:
                continue
            best = cand[np.argmin(dm[cand] + 0.05 * dr[cand])]
            ui = int(uidx[best])
            pks = parse_peaks(row["ms2"])
            is_rel_only = False
            if not pks:
                pks = parse_peaks(row["relative_ms2"])
                is_rel_only = bool(pks)
            if not pks:
                continue
            n_matched += 1
            tic = float(sum(i for _, i in pks))
            bp = float(max(i for _, i in pks))
            buckets.setdefault((ui, ce_int), []).append({
                "pmz": pmz, "rt": prt, "tic": tic, "bp": bp,
                "peaks": pks, "file": bn, "is_relative_only": is_rel_only,
            })

    print(f"Matched {n_matched}/{n_tot_scans} scans across {len(buckets)} (target, CE) pairs", flush=True)

    # Build consensus spectra
    rows = []
    for (ui, ce_int), scans in sorted(buckets.items()):
        u = ubq.iloc[ui]
        cid = u["Contaminant ID"]
        pol = u["pol"]
        tmz = float(u["m/z"])
        trt = float(u["Average TR (min)"])
        is_ghost = cid in RINGING_GHOST_IDS
        cons, meta = build_clean_consensus_2023(scans, tmz)
        if not cons:
            continue
        src_files = sorted(set(s["file"] for s in scans))
        rows.append({
            "paper_id": cid,
            "polarity": pol,
            "is_ringing_ghost": is_ghost,
            "target_mz": round(tmz, 5),
            "precursor_mz": meta["obs_prec_mz"],
            "adduct": u["Ion adduct"],
            "paper_rt_min": round(trt, 3),
            "apex_rt_min": meta["apex_rt_min"],
            "identity": str(u["Structural Identity (if available)"]).replace("\n", " "),
            "ce_ev": ce_int,
            "collision_energy": f"CID{ce_int}",
            "instrument": "Bruker_maXisII",
            "acq_mode": "Targeted_CID_2023CSV",
            "source_era": "2023_csv_no_ms1_purity",
            "precursor_purity": np.nan,
            "n_raw_scans": meta["n_raw_scans"],
            "n_sel_scans": meta["n_sel_scans"],
            "max_ms2_bp": meta["max_ms2_bp"],
            "max_ms2_tic": meta["max_ms2_tic"],
            "ms2_snr": meta["ms2_snr"],
            "n_peaks": meta["n_peaks"],
            "n_non_prec_gt5pct": meta["n_non_prec_gt5pct"],
            "prec_iso_int_frac": meta["prec_iso_int_frac"],
            "quality_tier": meta["quality_tier"],
            "source_files": ";".join(src_files),
            "consensus_ms2": json.dumps(cons),
        })

    out_df = pd.DataFrame(rows)
    # Self-check 0 <20 mDa splits & 0 >prec+2 Da
    split_err, above_err = 0, 0
    for _, r in out_df.iterrows():
        pks = json.loads(r["consensus_ms2"])
        mzs = [p[0] for p in pks]
        if any(m > float(r["precursor_mz"]) + 2.0001 for m in mzs) or any(m > float(r["target_mz"]) + 2.0001 for m in mzs):
            above_err += 1
        if any((mzs[i+1] - mzs[i]) < 0.0199 for i in range(len(mzs) - 1)):
            split_err += 1
    assert split_err == 0, f"Found {split_err} split-peak spectra!"
    assert above_err == 0, f"Found {above_err} above-precursor spectra!"

    out_df.to_parquet(os.path.join(OUT_DIR, "bruker_2023_cleaned_ms2.parquet"), index=False)
    out_df.to_csv(os.path.join(OUT_DIR, "bruker_2023_cleaned_ms2.csv"), index=False)

    print(f"\n=== CLEANED 2023 BRUKER MS2 SUMMARY ({len(out_df)} spectra; 0 splits, 0 >prec+2) ===")
    real_df = out_df[~out_df["is_ringing_ghost"]]
    print("All rows (incl ghosts) by (polarity, collision_energy, quality_tier):")
    print(pd.crosstab([out_df["polarity"], out_df["collision_energy"]], out_df["quality_tier"], margins=True).to_string())
    print("\nReal non-ghost rows by (polarity, collision_energy, quality_tier):")
    print(pd.crosstab([real_df["polarity"], real_df["collision_energy"]], real_df["quality_tier"], margins=True).to_string())

    # Check rescue of 2024 Bruker Targeted B23/B24 dropped Pos targets!
    b24 = pd.read_parquet(BRUK_2024_TGT_PQ)
    # Match Paper Pos UBQ (194 real) to 2024 Bruker Targeted
    pos_real_ubq = ubq[(ubq["pol"] == "Pos") & (~ubq["Contaminant ID"].isin(RINGING_GHOST_IDS))]
    missing_2024 = []
    for _, u in pos_real_ubq.iterrows():
        dm = np.abs(b24["target_mz"].values - float(u["m/z"]))
        dr = np.abs(b24["sched_rt_min"].values - float(u["Average TR (min)"]))
        cand = np.where((dm <= 0.025) & (dr <= 0.8))[0]
        if len(cand) == 0 or all(b24.iloc[c]["status"] == "no_ms2_scans" for c in cand):
            missing_2024.append((u["Contaminant ID"], float(u["m/z"]), float(u["Average TR (min)"])))
    rescued_40 = 0
    rescued_any = 0
    for cid, tmz, trt in missing_2024:
        sub = real_df[(real_df["polarity"] == "Pos") & (real_df["paper_id"] == cid) & ((real_df["target_mz"] - tmz).abs() < 0.02)]
        if len(sub) > 0:
            rescued_any += 1
        if len(sub[sub["ce_ev"] == 40]) > 0:
            rescued_40 += 1
    print(f"\nPos real UBQ missing/no-scans in 2024 Bruker Targeted: {len(missing_2024)} | Rescued by 2023 CSV (any CE): {rescued_any}/{len(missing_2024)} | Rescued at CID40: {rescued_40}/{len(missing_2024)}")

    # Cross-validate Cleaned 2023 CID40 vs 2024 Bruker / Agilent / QEHF A_High AND compare vs buggy Paper SI 40v!
    paper = pd.read_csv(PAPER_MS2_CSV)
    paper["pol"] = paper["Ion adduct"].apply(lambda s: "Neg" if str(s).strip().endswith("-") else "Pos")

    ag_pos = pd.read_parquet(AG_POS_PQ)
    ag_neg = pd.read_parquet(AG_NEG_PQ)
    qehf_pos = pd.read_parquet(QEHF_POS_PQ)
    qehf_neg = pd.read_parquet(QEHF_NEG_PQ)
    b24_dda_neg = pd.read_parquet(BRUK_2024_DDA_NEG_PQ)

    # Filter references to A_High
    b24_pos_ah = b24[(b24["status"] == "ok") & (~b24["chimeric_flag"].fillna(False).astype(bool)) & (~b24["low_frag_flag"].fillna(False).astype(bool))].copy()
    b24_neg_ah = b24_dda_neg[(b24_dda_neg["ce"] == "CID40") & (b24_dda_neg["status"] == "ok") & (~b24_dda_neg["chimeric_flag"].fillna(False).astype(bool)) & (~b24_dda_neg["low_frag_flag"].fillna(False).astype(bool))].copy()
    ag_pos_ah = ag_pos[ag_pos["quality_tier"] == "A_High"].copy()
    ag_neg_ah = ag_neg[ag_neg["quality_tier"] == "A_High"].copy()
    qehf_pos_ah = qehf_pos[qehf_pos["quality_tier"] == "A_High"].copy()
    qehf_neg_ah = qehf_neg[qehf_neg["quality_tier"] == "A_High"].copy()

    def run_cv(pol, ref_name, ref_df, mz_col, rt_col, pks_col, min_mz=0.0):
        c23 = real_df[(real_df["polarity"] == pol) & (real_df["ce_ev"] == 40) & (real_df["quality_tier"] == "A_High")]
        p_sub = paper[(paper["pol"] == pol) & (~paper["Contaminant ID"].isin(RINGING_GHOST_IDS))]
        rmz = ref_df[mz_col].values.astype(float)
        rrt = ref_df[rt_col].values.astype(float)

        s23_wp, s23_ewp, s23_np, s23_enp = [], [], [], []
        spap_wp, spap_ewp, spap_np, spap_enp = [], [], [], []

        for _, r23 in c23.iterrows():
            pmz = float(r23["precursor_mz"])
            prt = float(r23["paper_rt_min"])
            cand = np.where((np.abs(rmz - pmz) <= 0.025) & (np.abs(rrt - prt) <= 0.8))[0]
            if len(cand) == 0:
                continue
            ref_r = ref_df.iloc[cand[np.argmin(np.abs(rmz[cand] - pmz))]]
            rpks = parse_peaks(ref_r[pks_col])
            p23 = parse_peaks(r23["consensus_ms2"])
            if not rpks or not p23:
                continue
            cwp, ewp, cnp, enp = eval_sim(p23, rpks, pmz, min_mz=min_mz)
            if not np.isnan(cwp): s23_wp.append(cwp)
            if not np.isnan(ewp): s23_ewp.append(ewp)
            if not np.isnan(cnp): s23_np.append(cnp)
            if not np.isnan(enp): s23_enp.append(enp)

            # Same target in buggy Paper SI 40v
            dp = (p_sub["m/z"] - float(r23["target_mz"])).abs() + 0.01 * (p_sub["Average TR (min)"] - prt).abs()
            if len(dp):
                ppks = parse_peaks(p_sub.loc[dp.idxmin(), "relative_40v"])
                if ppks:
                    cwp2, ewp2, cnp2, enp2 = eval_sim(ppks, rpks, pmz, min_mz=min_mz)
                    if not np.isnan(cwp2): spap_wp.append(cwp2)
                    if not np.isnan(ewp2): spap_ewp.append(ewp2)
                    if not np.isnan(cnp2): spap_np.append(cnp2)
                    if not np.isnan(enp2): spap_enp.append(enp2)

        return {
            "polarity": pol,
            "reference": ref_name,
            "min_mz_da": min_mz,
            "n_clean2023": len(s23_wp),
            "clean2023_wp_cos": round(float(np.median(s23_wp)), 4) if s23_wp else np.nan,
            "clean2023_wp_ent": round(float(np.median(s23_ewp)), 4) if s23_ewp else np.nan,
            "clean2023_np_cos": round(float(np.median(s23_np)), 4) if s23_np else np.nan,
            "clean2023_np_ent": round(float(np.median(s23_enp)), 4) if s23_enp else np.nan,
            "n_paperSI": len(spap_wp),
            "paperSI_wp_cos": round(float(np.median(spap_wp)), 4) if spap_wp else np.nan,
            "paperSI_wp_ent": round(float(np.median(spap_ewp)), 4) if spap_ewp else np.nan,
            "paperSI_np_cos": round(float(np.median(spap_np)), 4) if spap_np else np.nan,
            "paperSI_np_ent": round(float(np.median(spap_enp)), 4) if spap_enp else np.nan,
        }

    # Check QEHF column names dynamically
    q_mz = "precursor_mz" if "precursor_mz" in qehf_pos_ah.columns else ("mz" if "mz" in qehf_pos_ah.columns else "ms1_mz")
    q_rt = "apex_rt_min" if "apex_rt_min" in qehf_pos_ah.columns else "rt_min"
    q_pk = "consensus_ms2" if "consensus_ms2" in qehf_pos_ah.columns else "peaks_json"

    cv_rows = [
        run_cv("Pos", "Bruker_2024_Tgt_CID40_AHigh", b24_pos_ah, "target_mz", "sched_rt_min", "consensus_ms2", 0.0),
        run_cv("Pos", "Agilent_6546_CID40_AHigh", ag_pos_ah, "ref_prec_mz", "sched_rt_min", "consensus_ms2", 0.0),
        run_cv("Pos", "Agilent_6546_CID40_AHigh", ag_pos_ah, "ref_prec_mz", "sched_rt_min", "consensus_ms2", 85.0),
        run_cv("Pos", "QEHF_sHCD40_AHigh", qehf_pos_ah, q_mz, q_rt, q_pk, 0.0),
        run_cv("Pos", "QEHF_sHCD40_AHigh", qehf_pos_ah, q_mz, q_rt, q_pk, 85.0),
        run_cv("Neg", "Bruker_2024_DDA_CID40_AHigh", b24_neg_ah, "precursor_mz", "rt_min", "consensus_ms2", 0.0),
        run_cv("Neg", "Agilent_6546_CID40_AHigh", ag_neg_ah, "ref_prec_mz", "sched_rt_min", "consensus_ms2", 0.0),
        run_cv("Neg", "QEHF_sHCD40_AHigh", qehf_neg_ah, q_mz, q_rt, q_pk, 0.0),
    ]
    cv_df = pd.DataFrame(cv_rows)
    cv_df.to_csv(os.path.join(OUT_DIR, "bruker_2023_cross_validation_summary.csv"), index=False)
    print("\n=== CROSS-VALIDATION: CLEANED 2023 CID40 vs BUGGY PAPER SI 40v ===")
    print(cv_df.to_string(index=False))
    print(f"\nDone in {time.time()-t0:.1f}s!")

if __name__ == "__main__":
    main()
