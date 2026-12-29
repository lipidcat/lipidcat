import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, sys, glob, time, json, math, re
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from agilent_reader import AgilentReader, parse_inclusion_list

EPP_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Agilent_6546_QTOF")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2")
os.makedirs(OUT_DIR, exist_ok=True)

UBQ_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
POS_MS1_PQ = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step2_ms1/agilent_pos_aligned_ms1.parquet")
NEG_MS1_PQ = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step2_ms1/agilent_neg_aligned_ms1.parquet")
GHOST_IDS = {"P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130"}

def compute_ms1_context(ms1_mzs, ms1_ints, prec_mz, iso_half=0.65):
    """Compute precursor MS1 intensity and precursor purity inside [-iso_half, +iso_half] Da."""
    if len(ms1_mzs) == 0:
        return 0.0, np.nan
    lo = np.searchsorted(ms1_mzs, prec_mz - iso_half)
    hi = np.searchsorted(ms1_mzs, prec_mz + iso_half)
    if lo >= hi:
        return 0.0, 0.0
    win_mzs = ms1_mzs[lo:hi]
    win_ints = ms1_ints[lo:hi]
    tot_int = float(np.sum(win_ints))
    if tot_int <= 0:
        return 0.0, 0.0
    tol = max(0.015, prec_mz * 20e-6)
    mask_p = np.abs(win_mzs - prec_mz) <= tol
    prec_int = float(np.max(win_ints[mask_p])) if np.any(mask_p) else 0.0
    iso_mask = mask_p | (np.abs(win_mzs - (prec_mz + 0.5017)) <= tol)
    purity = float(np.sum(win_ints[iso_mask]) / tot_int)
    return prec_int, purity

def enforce_min_spacing(peaks, min_da=0.020):
    """Merge any adjacent peaks closer than min_da (guarantees zero <20 mDa split peaks)."""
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

def build_consensus_spectrum(scans, ref_prec_mz, merge_tol_da=0.020, merge_tol_ppm=20.0, min_rel_int=0.5):
    """
    Build Agilent-calibrated consensus MS2 spectrum from targeted scans.
    Guarantees:
      - Zero peaks > ref_prec_mz + 2.0 Da
      - Zero split peaks < 20 mDa apart
      - Mutually exclusive quality tier in {A_High, B1_Chimeric, B2_LowFrag, C_LowSignal, D_NoMS2}
    """
    if not scans:
        return [], {
            "n_raw_scans": 0, "n_sel_scans": 0, "apex_rt_min": np.nan,
            "max_ms1_int": 0.0, "max_ms2_bp": 0.0,
            "precursor_purity": np.nan, "precursor_purity_0p5da": np.nan,
            "ms2_snr": 0.0, "n_fragments": 0, "n_non_prec_gt5pct": 0,
            "prec_iso_int_frac": np.nan, "quality_tier": "D_NoMS2",
        }, []

    max_ms1 = max(s["ms1_int"] for s in scans)
    max_tic = max(s["tic"] for s in scans)
    max_bp = max(s["base_peak"] for s in scans)

    # Select apex scans: prefer strong MS1 elution apex when real precursor present
    if max_ms1 >= 1000.0:
        sel = [s for s in scans if s["ms1_int"] >= 0.30 * max_ms1 and s["base_peak"] >= 250.0]
        if not sel:
            sel = [s for s in scans if s["ms1_int"] >= 0.15 * max_ms1 and s["base_peak"] >= 150.0]
    else:
        sel = []
    if not sel:
        sel = [s for s in scans if s["base_peak"] >= 0.30 * max_bp and s["base_peak"] >= 200.0]
    if not sel:
        sel = [max(scans, key=lambda x: x["base_peak"])]

    apex_scan = max(sel, key=lambda x: (x["ms1_int"], x["base_peak"], x["tic"]))
    am, ai = apex_scan["mzs"], apex_scan["ints"]
    amask = (am <= ref_prec_mz + 2.0) & (ai > 0)
    am, ai = am[amask], ai[amask]

    # Estimate noise floor from apex scan (median of bottom 50% of centroids)
    if len(ai) >= 20:
        noise_est = float(np.median(np.sort(ai)[:len(ai) // 2]))
    elif len(ai) >= 5:
        noise_est = float(np.percentile(ai, 25))
    else:
        noise_est = 100.0
    noise_est = max(noise_est, 50.0)
    apex_bp = float(np.max(ai)) if len(ai) > 0 else 0.0
    snr = float(apex_bp / noise_est) if apex_bp > 0 else 0.0

    # Apex peaks (cleaned)
    if apex_bp > 0:
        ap_min = max(150.0, 2.0 * noise_est)
        ap_raw = [(float(m), float(i)) for m, i in zip(am, ai) if i >= ap_min and (i / apex_bp * 100.0) >= min_rel_int]
        ap_raw = enforce_min_spacing(ap_raw, min_da=0.020)
        if ap_raw:
            abp2 = max(x[1] for x in ap_raw)
            apex_peaks = [(round(m, 5), round(i / abp2 * 100.0, 3)) for m, i in ap_raw if (i / abp2 * 100.0) >= min_rel_int]
        else:
            apex_peaks = []
    else:
        apex_peaks = []

    # Collect peaks across selected scans above noise floor
    all_pts = []
    for si, s in enumerate(sel):
        mzs, ints = s["mzs"], s["ints"]
        if len(mzs) == 0:
            continue
        smask = (mzs <= ref_prec_mz + 2.0) & (ints > 0)
        sm, si_arr = mzs[smask], ints[smask]
        if len(si_arr) == 0:
            continue
        sc_noise = float(np.median(np.sort(si_arr)[:len(si_arr) // 2])) if len(si_arr) >= 20 else 100.0
        sc_floor = max(150.0, 2.0 * max(sc_noise, 50.0))
        keep = si_arr >= sc_floor
        for m, i in zip(sm[keep], si_arr[keep]):
            all_pts.append((float(m), float(i), si))

    purities_1p3 = [s["purity_1p3"] for s in sel if not np.isnan(s["purity_1p3"])]
    purities_1p0 = [s["purity_1p0"] for s in sel if not np.isnan(s["purity_1p0"])]
    med_pur_1p3 = float(np.median(purities_1p3)) if purities_1p3 else np.nan
    med_pur_1p0 = float(np.median(purities_1p0)) if purities_1p0 else np.nan

    if not all_pts:
        return [], {
            "n_raw_scans": len(scans), "n_sel_scans": len(sel),
            "apex_rt_min": round(apex_scan["rt"], 3),
            "max_ms1_int": round(max_ms1, 1), "max_ms2_bp": round(max_bp, 1),
            "precursor_purity": round(med_pur_1p3, 3) if not np.isnan(med_pur_1p3) else np.nan,
            "precursor_purity_0p5da": round(med_pur_1p0, 3) if not np.isnan(med_pur_1p0) else np.nan,
            "ms2_snr": round(snr, 2), "n_fragments": 0, "n_non_prec_gt5pct": 0,
            "prec_iso_int_frac": np.nan, "quality_tier": "D_NoMS2",
        }, apex_peaks

    # Greedy intensity-descending clustering with min 20 mDa / 20 ppm
    all_pts.sort(key=lambda x: x[1], reverse=True)
    clusters = []  # [sum_wmz, sum_w, scan_set, max_single_int]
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
        rel = sum_w / max_c_int * 100.0
        if (len(sset) >= min_scans or rel >= 15.0) and rel >= min_rel_int:
            kept.append((cmz, sum_w))
    if not kept:
        kept = [(c[0] / c[1], c[1]) for c in clusters if (c[1] / max_c_int * 100.0) >= min_rel_int]

    # Enforce strict >= 20 mDa spacing and <= ref_prec_mz + 2.0 Da
    kept = [(m, w) for m, w in kept if m <= ref_prec_mz + 2.0]
    kept = enforce_min_spacing(kept, min_da=0.020)
    kept = [(m, w) for m, w in kept if m <= ref_prec_mz + 2.0]

    if not kept:
        return [], {
            "n_raw_scans": len(scans), "n_sel_scans": n_sel,
            "apex_rt_min": round(apex_scan["rt"], 3),
            "max_ms1_int": round(max_ms1, 1), "max_ms2_bp": round(max_bp, 1),
            "precursor_purity": round(med_pur_1p3, 3) if not np.isnan(med_pur_1p3) else np.nan,
            "precursor_purity_0p5da": round(med_pur_1p0, 3) if not np.isnan(med_pur_1p0) else np.nan,
            "ms2_snr": round(snr, 2), "n_fragments": 0, "n_non_prec_gt5pct": 0,
            "prec_iso_int_frac": np.nan, "quality_tier": "D_NoMS2",
        }, apex_peaks

    max_k = max(k[1] for k in kept)
    cons_peaks = [(round(m, 5), round(w / max_k * 100.0, 3)) for m, w in kept if (w / max_k * 100.0) >= min_rel_int]

    # Precursor-dominated check including isotopes in [-0.5, +2.5] Da!
    in_prec_iso = lambda mz: (-0.5 <= (mz - ref_prec_mz) <= 2.5)
    prec_iso_int = sum(p[1] for p in cons_peaks if in_prec_iso(p[0]))
    tot_frag_int = sum(p[1] for p in cons_peaks)
    prec_iso_frac = prec_iso_int / tot_frag_int if tot_frag_int > 0 else 1.0
    n_non_prec_gt5 = sum(1 for p in cons_peaks if (not in_prec_iso(p[0])) and p[1] >= 5.0)

    # Mutually exclusive tiering (strict priority order!)
    if len(cons_peaks) == 0:
        tier = "D_NoMS2"
    elif max_bp < 500.0 or snr < 3.5:
        tier = "C_LowSignal"
    elif (not np.isnan(med_pur_1p3)) and (med_pur_1p3 < 0.70):
        tier = "B1_Chimeric"
    elif (prec_iso_frac > 0.85 and n_non_prec_gt5 <= 1) or len(cons_peaks) < 2:
        tier = "B2_LowFrag"
    else:
        tier = "A_High"

    meta = {
        "n_raw_scans": len(scans),
        "n_sel_scans": n_sel,
        "apex_rt_min": round(apex_scan["rt"], 3),
        "max_ms1_int": round(max_ms1, 1),
        "max_ms2_bp": round(max_bp, 1),
        "precursor_purity": round(med_pur_1p3, 3) if not np.isnan(med_pur_1p3) else np.nan,
        "precursor_purity_0p5da": round(med_pur_1p0, 3) if not np.isnan(med_pur_1p0) else np.nan,
        "ms2_snr": round(snr, 2),
        "n_fragments": len(cons_peaks),
        "n_non_prec_gt5pct": n_non_prec_gt5,
        "prec_iso_int_frac": round(prec_iso_frac, 3),
        "quality_tier": tier,
    }
    return cons_peaks, meta, apex_peaks

def extract_scans_from_file(d_path):
    """Extract all targeted MS2 scans + parent MS1 context for each target in a .d file."""
    tgts = parse_inclusion_list(d_path)
    buckets = {i: [] for i in range(len(tgts))}
    if not tgts:
        return tgts, buckets, 0

    try:
        r_ctx = AgilentReader(d_path)
        r_ctx.__enter__()
    except Exception as e:
        print(f"  [SKIP EMPTY/CORRUPT] {os.path.basename(d_path)}: {str(e).splitlines()[0]}", flush=True)
        return tgts, buckets, 0
    try:
        r = r_ctx
        recs = r.get_scan_records(0.15, 25.5)
        ms2_recs = [x for x in recs if x["ms_level"] == 2]
        parent_cache = {}
        for rec in ms2_recs:
            pmz = rec["prec_mz"]
            rt = rec["rt_min"]
            best_ti, best_score = None, 1e9
            for ti, t in enumerate(tgts):
                if abs(pmz - t["target_mz"]) <= 0.05 and abs(rt - t["sched_rt_min"]) <= (t["delta_rt_min"] + 0.15):
                    sc = abs(pmz - t["target_mz"]) + 0.01 * abs(rt - t["sched_rt_min"])
                    if sc < best_score:
                        best_score = sc
                        best_ti = ti
            if best_ti is None:
                continue
            mzs, ints = r.get_centroid_spectrum(rec["scan_idx"])
            if len(ints) == 0:
                continue
            # Filter below target+2.5 immediately to keep memory tiny
            tmz = tgts[best_ti]["target_mz"]
            sub = mzs <= tmz + 2.5
            mzs, ints = mzs[sub], ints[sub]
            if len(ints) == 0:
                continue
            bp = float(np.max(ints))
            tic = float(np.sum(ints))

            pidx = rec["parent_ms1_idx"]
            if pidx >= 0:
                if pidx not in parent_cache:
                    parent_cache[pidx] = r.get_centroid_spectrum(pidx)
                ms1_mzs, ms1_ints = parent_cache[pidx]
            else:
                ms1_mzs, ms1_ints = np.empty(0), np.empty(0)

            ms1_i, pur_1p3 = compute_ms1_context(ms1_mzs, ms1_ints, tmz, iso_half=0.65)
            _, pur_1p0 = compute_ms1_context(ms1_mzs, ms1_ints, tmz, iso_half=0.50)

            buckets[best_ti].append({
                "rt": rt, "pmz": pmz, "ms1_int": ms1_i,
                "purity_1p3": pur_1p3, "purity_1p0": pur_1p0,
                "tic": tic, "base_peak": bp, "mzs": mzs, "ints": ints,
                "file": os.path.basename(d_path),
            })
    finally:
        r_ctx.__exit__(None, None, None)
    return tgts, buckets, len(ms2_recs)

def cosine_sim(p1, p2, tol_da=0.020):
    if not p1 or not p2:
        return np.nan
    m1 = np.array([x[0] for x in p1]); i1 = np.array([x[1] for x in p1])
    m2 = np.array([x[0] for x in p2]); i2 = np.array([x[1] for x in p2])
    n1 = np.linalg.norm(i1); n2 = np.linalg.norm(i2)
    if n1 == 0 or n2 == 0:
        return 0.0
    used = set()
    dot = 0.0
    for idx1 in np.argsort(-i1):
        diffs = np.abs(m2 - m1[idx1])
        cand = np.where(diffs <= tol_da)[0]
        cand = [c for c in cand if c not in used]
        if cand:
            best = min(cand, key=lambda c: diffs[c])
            used.add(best)
            dot += i1[idx1] * i2[best]
    return float(dot / (n1 * n2))

def write_msp(df, msp_path, polarity):
    ion_mode = "Positive" if polarity == "Pos" else "Negative"
    n_written = 0
    with open(msp_path, "w", encoding="utf-8") as f:
        for _, r in df.iterrows():
            peaks = json.loads(r["consensus_ms2"])
            if not peaks:
                continue
            n_written += 1
            cid = r["contaminant_id"]
            pmz = float(r["ref_prec_mz"])
            rt = float(r["apex_rt_min"]) if pd.notna(r["apex_rt_min"]) else float(r["sched_rt_min"])
            name = f"Agilent6546_{polarity}_{cid}_mz{pmz:.4f}_RT{rt:.2f}"
            f.write(f"NAME: {name}\n")
            f.write(f"PRECURSORMZ: {pmz:.5f}\n")
            f.write(f"PRECURSORTYPE: {r['adduct']}\n")
            f.write(f"RETENTIONTIME: {rt:.3f}\n")
            f.write(f"IONMODE: {ion_mode}\n")
            f.write("INSTRUMENTTYPE: QTOF\n")
            f.write("INSTRUMENT: Agilent 6546 Q-TOF\n")
            f.write("COLLISIONENERGY: 40 eV\n")
            f.write("ISOLATIONWIDTH: Narrow (~1.3 amu)\n")
            f.write(f"COMMENT: tier={r['quality_tier']};batch={r['best_batch']};purity={r['precursor_purity']};snr={r['ms2_snr']};id={r['identity']};ghost={r['is_bruker_ringing_ghost']}\n")
            f.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                f.write(f"{m:.5f} {i:.3f}\n")
            f.write("\n")
    return n_written

def process_polarity(polarity, ubq_df, ms1_df, batch_specs):
    """
    batch_specs: list of (batch_name, list_of_d_paths)
    Returns (per_batch_df, master_df)
    """
    # Index UBQ by (round(mz,3), round(rt,1)) for exact 1-to-1 lookup
    ubq_lookup = {}
    for _, u in ubq_df.iterrows():
        k = (round(float(u["m/z"]), 3), round(float(u["Average TR (min)"]), 1))
        ubq_lookup[k] = u

    # Collect scans per (batch, target_key)
    scans_by_batch_tgt = {bname: {} for bname, _ in batch_specs}
    tgt_meta_map = {}

    for bname, d_files in batch_specs:
        print(f"\n=== [{polarity}] Batch {bname}: {len(d_files)} .d files ===", flush=True)
        tb = time.time()
        for d in d_files:
            bn = os.path.basename(d)
            tgts, buckets, n_ms2 = extract_scans_from_file(d)
            for ti, t in enumerate(tgts):
                k = (round(t["target_mz"], 3), round(t["sched_rt_min"], 1))
                tgt_meta_map[k] = t
                scans_by_batch_tgt[bname].setdefault(k, []).extend(buckets[ti])
        print(f"  Extracted {bname} in {time.time()-tb:.1f}s ({len(scans_by_batch_tgt[bname])} unique targets)", flush=True)

    # Build per-batch consensus table
    per_batch_rows = []
    batch_cons_lookup = {}  # (bname, k) -> (cons_peaks, meta, apex_peaks)
    for bname, _ in batch_specs:
        for k, scans in sorted(scans_by_batch_tgt[bname].items()):
            u = ubq_lookup.get(k)
            tmz = float(u["m/z"]) if u is not None else tgt_meta_map[k]["target_mz"]
            trt = float(u["Average TR (min)"]) if u is not None else tgt_meta_map[k]["sched_rt_min"]
            cid = u["Contaminant ID"] if u is not None else f"UNK_{tmz:.4f}"
            adduct = u["Ion adduct"] if u is not None else ""
            ident = str(u["Structural Identity (if available)"]).replace("\n", " ") if u is not None else ""
            is_ghost = cid in GHOST_IDS

            # Reference precursor m/z: match MS1 feature if available, else target_mz
            ref_pmz = tmz
            ms1_fid, ms1_mz, ms1_rt, ms1_h = None, np.nan, np.nan, 0.0
            if ms1_df is not None and len(ms1_df) > 0:
                d_ppm = np.abs(ms1_df["mz"].values - tmz) / tmz * 1e6
                d_rt = np.abs(ms1_df["rt_min"].values - trt)
                cand = np.where((d_ppm <= 15.0) & (d_rt <= 1.2))[0]
                if len(cand) > 0:
                    best = cand[np.argmax(ms1_df["Sample_height_max"].values[cand])]
                    ms1_fid = ms1_df.iloc[best]["feature_id"]
                    ms1_mz = float(ms1_df.iloc[best]["mz"])
                    ms1_rt = float(ms1_df.iloc[best]["rt_min"])
                    ms1_h = float(ms1_df.iloc[best]["Sample_height_max"])
                    ref_pmz = ms1_mz

            cons, meta, apex = build_consensus_spectrum(scans, ref_pmz)
            batch_cons_lookup[(bname, k)] = (cons, meta, apex, ref_pmz, ms1_fid, ms1_mz, ms1_rt, ms1_h)
            per_batch_rows.append({
                "polarity": polarity, "batch": bname, "contaminant_id": cid,
                "is_bruker_ringing_ghost": is_ghost,
                "target_mz": round(tmz, 5), "sched_rt_min": round(trt, 3),
                "ref_prec_mz": round(ref_pmz, 5), "adduct": adduct, "identity": ident,
                "ms1_feature_id": ms1_fid, "ms1_mz": ms1_mz, "ms1_rt_min": ms1_rt, "ms1_height": ms1_h,
                "ce": "CID40", "iso_width": "Narrow (~1.3 amu)",
                **meta,
                "consensus_ms2": json.dumps(cons),
                "apex_ms2": json.dumps(apex),
            })

    per_batch_df = pd.DataFrame(per_batch_rows)

    # Build MASTER unified consensus library (1 row per unique UBQ target: 204 Pos / 64 Neg)
    # Priority: rank batches by tier quality (A_High > B2_LowFrag > B1_Chimeric > C_LowSignal > D_NoMS2),
    # then by max_ms2_bp! Also if E27-BX and E30-BX BOTH achieve A_High, build merged E27+E30 consensus
    # and report E27-vs-E30 cosine reproducibility!
    tier_rank = {"A_High": 4, "B2_LowFrag": 3, "B1_Chimeric": 2, "C_LowSignal": 1, "D_NoMS2": 0}
    master_rows = []
    for _, u in ubq_df.iterrows():
        k = (round(float(u["m/z"]), 3), round(float(u["Average TR (min)"]), 1))
        cid = u["Contaminant ID"]
        tmz = float(u["m/z"])
        trt = float(u["Average TR (min)"])
        adduct = u["Ion adduct"]
        ident = str(u["Structural Identity (if available)"]).replace("\n", " ")
        is_ghost = cid in GHOST_IDS

        # Gather per-batch results
        b_res = {bname: batch_cons_lookup.get((bname, k)) for bname, _ in batch_specs}
        e27_r = b_res.get("E27-BX")
        e30_r = b_res.get("E30-BX")
        bx3x_r = b_res.get("E30-BX3X")

        e27_tier = e27_r[1]["quality_tier"] if e27_r else "D_NoMS2"
        e30_tier = e30_r[1]["quality_tier"] if e30_r else "D_NoMS2"
        bx3x_tier = bx3x_r[1]["quality_tier"] if bx3x_r else "NotTargeted"

        # Reproducibility between E27 and E30
        cos_e27_e30 = np.nan
        if e27_r and e30_r and e27_r[0] and e30_r[0]:
            cos_e27_e30 = round(cosine_sim(e27_r[0], e30_r[0]), 4)

        # Decide best consensus:
        # 1) If E27 and E30 are BOTH A_High (and cosine >= 0.7), merge their scans into a joint E27+E30 consensus!
        # 2) Otherwise pick the best-ranked batch among available batches (E27-BX, E30-BX, E30-BX3X)
        #    Note: track whether E30-BX3X upgraded the tier vs E27/E30!
        e27_e30_best_rank = max(tier_rank[e27_tier], tier_rank[e30_tier])
        bx3x_upgraded = (bx3x_r is not None) and (tier_rank.get(bx3x_tier, -1) > e27_e30_best_rank)

        if e27_tier == "A_High" and e30_tier == "A_High" and (pd.notna(cos_e27_e30) and cos_e27_e30 >= 0.70):
            joint_scans = scans_by_batch_tgt["E27-BX"].get(k, []) + scans_by_batch_tgt["E30-BX"].get(k, [])
            ref_pmz = e27_r[3]
            cons, meta, apex = build_consensus_spectrum(joint_scans, ref_pmz)
            if meta["quality_tier"] == "A_High":
                best_batch = "E27+E30_Merged"
                ms1_fid, ms1_mz, ms1_rt, ms1_h = e27_r[4], e27_r[5], e27_r[6], e27_r[7]
            else:
                # Guard against accidental tier downgrade from merging: fall back to stronger A_High batch
                br = e27_r if e27_r[1]["max_ms2_bp"] >= e30_r[1]["max_ms2_bp"] else e30_r
                best_batch = "E27-BX" if br is e27_r else "E30-BX"
                cons, meta, apex, ref_pmz, ms1_fid, ms1_mz, ms1_rt, ms1_h = br
        else:
            # Pick best available batch by (tier_rank, max_ms2_bp)
            cands = []
            for bname, _ in batch_specs:
                br = b_res.get(bname)
                if br is not None:
                    tr = tier_rank[br[1]["quality_tier"]]
                    cands.append((tr, br[1]["max_ms2_bp"], bname, br))
            cands.sort(key=lambda x: (x[0], x[1]), reverse=True)
            _, _, best_batch, br = cands[0]
            cons, meta, apex, ref_pmz, ms1_fid, ms1_mz, ms1_rt, ms1_h = br

        master_rows.append({
            "polarity": polarity, "contaminant_id": cid,
            "is_bruker_ringing_ghost": is_ghost,
            "target_mz": round(tmz, 5), "sched_rt_min": round(trt, 3),
            "ref_prec_mz": round(ref_pmz, 5), "adduct": adduct, "identity": ident,
            "ms1_feature_id": ms1_fid, "ms1_mz": ms1_mz, "ms1_rt_min": ms1_rt, "ms1_height": ms1_h,
            "best_batch": best_batch,
            "e27_tier": e27_tier, "e30_tier": e30_tier, "e30_bx3x_tier": bx3x_tier,
            "e30_bx3x_upgraded_tier": bx3x_upgraded,
            "e27_max_bp": e27_r[1]["max_ms2_bp"] if e27_r else 0.0,
            "e30_max_bp": e30_r[1]["max_ms2_bp"] if e30_r else 0.0,
            "e30_bx3x_max_bp": bx3x_r[1]["max_ms2_bp"] if bx3x_r else np.nan,
            "cos_e27_vs_e30": cos_e27_e30,
            "ce": "CID40", "iso_width": "Narrow (~1.3 amu)",
            **meta,
            "consensus_ms2": json.dumps(cons),
            "apex_ms2": json.dumps(apex),
        })

    master_df = pd.DataFrame(master_rows)
    return per_batch_df, master_df

def analyze_b07_variants():
    """Analyze the 7 B07 scan-rate optimization files in E30-BX3X."""
    b07_files = sorted(glob.glob(os.path.join(EPP_DIR, "Pos_Eppendorf-E30-BX3X_MS2_CID40_FullRange_B07*_20250218.d")))
    rows = []
    for d in b07_files:
        bn = os.path.basename(d)
        tgts, buckets, n_ms2 = extract_scans_from_file(d)
        tiers = {}
        bps, snrs, nfrags = [], [], []
        for ti, t in enumerate(tgts):
            cons, meta, _ = build_consensus_spectrum(buckets[ti], t["target_mz"])
            tiers[meta["quality_tier"]] = tiers.get(meta["quality_tier"], 0) + 1
            bps.append(meta["max_ms2_bp"])
            snrs.append(meta["ms2_snr"])
            nfrags.append(meta["n_fragments"])
        rows.append({
            "file": bn,
            "n_targets": len(tgts),
            "n_ms2_scans": n_ms2,
            "acq_time_ms": tgts[0]["acq_time_ms"] if tgts else np.nan,
            "A_High": tiers.get("A_High", 0),
            "B1_Chimeric": tiers.get("B1_Chimeric", 0),
            "B2_LowFrag": tiers.get("B2_LowFrag", 0),
            "C_LowSignal": tiers.get("C_LowSignal", 0),
            "D_NoMS2": tiers.get("D_NoMS2", 0),
            "med_max_bp": round(float(np.median(bps)), 1),
            "med_snr": round(float(np.median(snrs)), 1),
            "med_n_frags": round(float(np.median(nfrags)), 1),
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_DIR, "e30_bx3x_b07_optimization_comparison.csv"), index=False)
    print("\n=== E30-BX3X B07 SCAN-RATE OPTIMIZATION VARIANTS ===")
    print(df.to_string(index=False))

def main():
    t0 = time.time()
    ubq = pd.read_csv(UBQ_CSV)
    ubq["pol"] = ubq["Ion adduct"].apply(lambda s: "Neg" if str(s).strip().endswith("-") else "Pos")
    ubq_pos = ubq[ubq["pol"] == "Pos"].reset_index(drop=True)
    ubq_neg = ubq[ubq["pol"] == "Neg"].reset_index(drop=True)

    pos_ms1 = pd.read_parquet(POS_MS1_PQ) if os.path.exists(POS_MS1_PQ) else None
    neg_ms1 = pd.read_parquet(NEG_MS1_PQ) if os.path.exists(NEG_MS1_PQ) else None

    # --- POS TARGETED CID40 ---
    pos_e27 = sorted(glob.glob(os.path.join(EPP_DIR, "Pos_Eppendorf-E27-BX_MS2_CID40_*.d")))
    pos_e30 = sorted(glob.glob(os.path.join(EPP_DIR, "Pos_Eppendorf-E30-BX_MS2_CID40_*.d")))
    # Core 20 E30-BX3X files (B01..B20, excluding the 7 B07-* method optimization runs)
    pos_bx3x = sorted([
        d for d in glob.glob(os.path.join(EPP_DIR, "Pos_Eppendorf-E30-BX3X_MS2_CID40_*.d"))
        if "_B07-" not in os.path.basename(d)
    ])

    pos_per_batch, pos_master = process_polarity(
        "Pos", ubq_pos, pos_ms1,
        [("E27-BX", pos_e27), ("E30-BX", pos_e30), ("E30-BX3X", pos_bx3x)]
    )
    pos_per_batch.to_parquet(os.path.join(OUT_DIR, "agilent_pos_per_batch_ms2.parquet"), index=False)
    pos_master.to_parquet(os.path.join(OUT_DIR, "agilent_pos_targeted_cid40_library.parquet"), index=False)
    pos_master.drop(columns=["apex_ms2"]).to_csv(os.path.join(OUT_DIR, "agilent_pos_targeted_cid40_library.csv"), index=False)
    n_pos_msp = write_msp(pos_master, os.path.join(OUT_DIR, "Agilent6546_Eppendorf_Pos_Targeted_CID40.msp"), "Pos")

    # --- NEG TARGETED CID40 ---
    neg_e27 = sorted(glob.glob(os.path.join(EPP_DIR, "Neg_Eppendorf-E27-BX_MS2_CID40_*.d")))
    neg_e30 = sorted(glob.glob(os.path.join(EPP_DIR, "Neg_Eppendorf-E30-BX_MS2_CID40_*.d")))

    neg_per_batch, neg_master = process_polarity(
        "Neg", ubq_neg, neg_ms1,
        [("E27-BX", neg_e27), ("E30-BX", neg_e30)]
    )
    neg_per_batch.to_parquet(os.path.join(OUT_DIR, "agilent_neg_per_batch_ms2.parquet"), index=False)
    neg_master.to_parquet(os.path.join(OUT_DIR, "agilent_neg_targeted_cid40_library.parquet"), index=False)
    neg_master.drop(columns=["apex_ms2"]).to_csv(os.path.join(OUT_DIR, "agilent_neg_targeted_cid40_library.csv"), index=False)
    n_neg_msp = write_msp(neg_master, os.path.join(OUT_DIR, "Agilent6546_Eppendorf_Neg_Targeted_CID40.msp"), "Neg")

    # --- B07 optimization variants ---
    analyze_b07_variants()

    # --- SUMMARY REPORT ---
    print("\n================ STEP 3 SUMMARY ================")
    for label, mdf, pbdf, nmsp in [("POS", pos_master, pos_per_batch, n_pos_msp), ("NEG", neg_master, neg_per_batch, n_neg_msp)]:
        print(f"\n[{label}] Master library: {len(mdf)} targets, MSP entries: {nmsp}")
        print("  Master quality_tier counts:")
        vc = mdf["quality_tier"].value_counts()
        for t in ["A_High", "B1_Chimeric", "B2_LowFrag", "C_LowSignal", "D_NoMS2"]:
            c = int(vc.get(t, 0))
            print(f"    {t:14s}: {c:3d} ({100*c/len(mdf):5.1f}%)")
        print(f"    SUM           : {vc.sum():3d} ({100*vc.sum()/len(mdf):5.1f}%)")
        print("  Per-batch quality_tier counts:")
        print(pd.crosstab(pbdf["batch"], pbdf["quality_tier"]).to_string())
        cos_v = mdf["cos_e27_vs_e30"].dropna()
        if len(cos_v):
            a_cos = mdf[(mdf["e27_tier"] == "A_High") & (mdf["e30_tier"] == "A_High")]["cos_e27_vs_e30"].dropna()
            print(f"  E27 vs E30 cosine: all_nonempty med={cos_v.median():.4f} (n={len(cos_v)}); both_A_High med={a_cos.median():.4f} (n={len(a_cos)})")
        if label == "POS":
            up = mdf[mdf["e30_bx3x_upgraded_tier"]]
            print(f"  E30-BX3X tier upgrades vs E27/E30: {len(up)} targets")
            if len(up):
                print(up[["contaminant_id", "target_mz", "e27_tier", "e30_tier", "e30_bx3x_tier", "e30_max_bp", "e30_bx3x_max_bp"]].to_string(index=False))
            # Check MS2 BP ratio E30-BX3X / E30-BX across all 164 targeted
            sub3x = mdf[mdf["e30_bx3x_max_bp"].notna() & (mdf["e30_max_bp"] >= 500) & (mdf["e30_bx3x_max_bp"] >= 500)]
            if len(sub3x):
                rat = sub3x["e30_bx3x_max_bp"] / sub3x["e30_max_bp"]
                print(f"  E30-BX3X / E30-BX MS2 base-peak ratio (n={len(sub3x)}): median={rat.median():.2f}x (IQR {rat.quantile(0.25):.2f}..{rat.quantile(0.75):.2f}x)")
            # Check Bruker 10 ringing ghosts in Pos MS2!
            gh = mdf[mdf["is_bruker_ringing_ghost"]]
            print("  Bruker 10 ringing ghost peaks in Pos MS2:")
            print(gh[["contaminant_id", "target_mz", "quality_tier", "precursor_purity", "max_ms1_int", "max_ms2_bp"]].to_string(index=False))

    print(f"\nStep 3 finished in {time.time()-t0:.1f}s!")

if __name__ == "__main__":
    main()
