import json
import math
import numpy as np
import pandas as pd
import ms_entropy as me


def build_qehf_consensus(
    scans,
    prec_mz,
    merge_tol_da=0.005,
    merge_tol_ppm=10.0,
    min_rel_int=0.5,
    low_sig_bp=3000.0,
    low_sig_snr=5.0,
    max_frag_offset_da=2.0,
    min_peak_sep_da=0.0205,
):
    """
    Build Orbitrap (QE HF 30K) consensus MS2 spectrum from a list of scan dicts.
    Each scan dict must have: rt_min, prec_mz, ms1_int, purity, tic, base_peak, snr, noise_med, peaks (list of [mz, int]).
    Returns (cons_peaks, meta_dict, apex_peaks).
    """
    if not scans:
        return [], {
            "n_raw_scans": 0, "n_sel_scans": 0, "apex_rt_min": np.nan,
            "max_ms1_int": 0.0, "max_ms2_bp": 0.0, "precursor_purity": np.nan,
            "ms2_snr": 0.0, "n_fragments": 0, "n_non_prec_gt5pct": 0,
            "precursor_int_frac": np.nan, "precursor_iso_frac": np.nan,
            "low_frag_flag": False, "chimeric_flag": False,
            "status": "no_ms2_scans", "quality_tier": "D_NoMS2",
        }, []

    max_ms1 = max(float(s["ms1_int"]) for s in scans)
    max_tic = max(float(s["tic"]) for s in scans)
    max_bp = max(float(s["base_peak"]) for s in scans)
    max_snr = max(float(s.get("snr", 0.0)) for s in scans)

    if max_ms1 >= 1e4:
        sel = [s for s in scans if s["ms1_int"] >= 0.30 * max_ms1 and s["base_peak"] >= 1000.0]
        if not sel:
            sel = [s for s in scans if s["ms1_int"] >= 0.15 * max_ms1 and s["base_peak"] >= 500.0]
    else:
        sel = []
    if not sel:
        sel = [s for s in scans if s["tic"] >= 0.30 * max_tic and s["base_peak"] >= 500.0]
    if not sel:
        sel = [max(scans, key=lambda x: x["base_peak"])]

    apex_scan = max(sel, key=lambda x: (x["ms1_int"], x["tic"], x["base_peak"]))
    ap = apex_scan["peaks"]
    if ap:
        arr = np.array(ap, dtype=np.float64)
        mask = (arr[:, 0] <= prec_mz + max_frag_offset_da) & (arr[:, 1] > 0)
        arr = arr[mask]
        if len(arr) > 0:
            abp = float(arr[:, 1].max())
            apex_peaks = [
                [round(float(m), 5), round(float(i / abp * 100.0), 3)]
                for m, i in arr if (i / abp * 100.0) >= min_rel_int
            ]
        else:
            apex_peaks = []
    else:
        apex_peaks = []

    all_pts = []
    for si, s in enumerate(sel):
        for m, i in s["peaks"]:
            if m <= prec_mz + max_frag_offset_da and i > 0:
                all_pts.append((float(m), float(i), si))

    if not all_pts:
        return [], {
            "n_raw_scans": len(scans), "n_sel_scans": len(sel),
            "apex_rt_min": round(float(apex_scan["rt_min"]), 3),
            "max_ms1_int": round(max_ms1, 1), "max_ms2_bp": round(max_bp, 1),
            "precursor_purity": np.nan, "ms2_snr": round(max_snr, 2),
            "n_fragments": 0, "n_non_prec_gt5pct": 0,
            "precursor_int_frac": np.nan, "precursor_iso_frac": np.nan,
            "low_frag_flag": False, "chimeric_flag": False,
            "status": "empty", "quality_tier": "D_NoMS2",
        }, apex_peaks

    # Greedy intensity-weighted clustering (highest intensity first)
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
            kept.append((cmz, sum_w, len(sset)))
    if not kept:
        kept = [(c[0] / c[1], c[1], len(c[2])) for c in clusters if (c[1] / max_c_int * 100.0) >= min_rel_int]

    # Post-consensus Orbitrap eFT de-ringing & <20 mDa split-peak suppression:
    # Greedy intensity-descending; suppresses weaker side-lobes/noise bursts within min_peak_sep_da
    # while preserving the stronger peak's exact Orbitrap m/z.
    kept.sort(key=lambda x: x[1], reverse=True)
    deringed = []
    for cmz, sum_w, nsc in kept:
        if any(abs(cmz - dmz) < min_peak_sep_da for dmz, _, _ in deringed):
            continue
        deringed.append((cmz, sum_w, nsc))

    deringed.sort(key=lambda x: x[0])
    max_k = max(k[1] for k in deringed)
    cons_peaks = [[round(k[0], 5), round(k[1] / max_k * 100.0, 3)] for k in deringed]

    # Precursor fraction metrics:
    # 1) strict +-0.5 Da (for comparison with Bruker step3)
    # 2) [-0.5, +2.5] Da including M+1/M+2 precursor isotopes (exact rule for B2_LowFrag!)
    tot_int = sum(p[1] for p in cons_peaks)
    prec_strict = sum(p[1] for p in cons_peaks if abs(p[0] - prec_mz) <= 0.5)
    prec_iso = sum(p[1] for p in cons_peaks if -0.5 <= (p[0] - prec_mz) <= 2.5)
    prec_frac = prec_strict / tot_int if tot_int > 0 else 1.0
    prec_iso_frac = prec_iso / tot_int if tot_int > 0 else 1.0
    n_non_prec_gt5 = sum(1 for p in cons_peaks if not (-0.5 <= (p[0] - prec_mz) <= 2.5) and p[1] >= 5.0)

    purities = [float(s["purity"]) for s in sel if pd.notna(s["purity"])]
    med_purity = float(np.median(purities)) if purities else np.nan
    snrs = [float(s.get("snr", 0.0)) for s in sel]
    apex_snr = float(apex_scan.get("snr", max(snrs) if snrs else 0.0))

    # Close 1-peak A_High loophole: require >=2 peaks in addition to non-precursor fragmentation check
    low_frag = bool((tot_int > 0 and prec_iso_frac >= 0.80 and n_non_prec_gt5 <= 1) or len(cons_peaks) < 2)
    chimeric = bool(not np.isnan(med_purity) and med_purity < 0.70)
    is_ok_sig = bool(max_bp >= low_sig_bp and apex_snr >= low_sig_snr)

    # Mutually exclusive quality tier (priority: D_NoMS2 > C_LowSignal > B2_LowFrag > B1_Chimeric > A_High)
    if not cons_peaks:
        tier = "D_NoMS2"
    elif not is_ok_sig:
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
        "apex_rt_min": round(float(apex_scan["rt_min"]), 3),
        "max_ms1_int": round(max_ms1, 1),
        "max_ms2_bp": round(max_bp, 1),
        "precursor_purity": round(med_purity, 3) if not np.isnan(med_purity) else np.nan,
        "ms2_snr": round(apex_snr, 2),
        "n_fragments": len(cons_peaks),
        "n_non_prec_gt5pct": int(n_non_prec_gt5),
        "precursor_int_frac": round(prec_frac, 3),
        "precursor_iso_frac": round(prec_iso_frac, 3),
        "low_frag_flag": low_frag,
        "chimeric_flag": chimeric,
        "status": "ok" if is_ok_sig else "low_signal",
        "quality_tier": tier,
    }
    return cons_peaks, meta, apex_peaks


def to_clean_array(peaks, min_rel=0.5):
    if not peaks:
        return np.zeros((0, 2), dtype=np.float32)
    arr = np.array(peaks, dtype=np.float32)
    if arr.ndim != 2 or arr.shape[1] != 2 or len(arr) == 0:
        return np.zeros((0, 2), dtype=np.float32)
    max_i = float(arr[:, 1].max())
    if max_i <= 0:
        return np.zeros((0, 2), dtype=np.float32)
    arr[:, 1] = arr[:, 1] / max_i * 100.0
    if min_rel > 0:
        arr = arr[arr[:, 1] >= min_rel]
    return arr


def _strip_precursor(arr, prec_mz, mode="iso"):
    if prec_mz is None or len(arr) == 0:
        return arr
    if mode == "strict":
        return arr[np.abs(arr[:, 0] - prec_mz) > 0.5]
    elif mode == "iso":
        # remove [-0.5, +2.5] Da (precursor + M+1/M+2 isotopes)
        d = arr[:, 0] - prec_mz
        return arr[(d < -0.5) | (d > 2.5)]
    return arr


def cosine_sim(p1, p2, tol=0.02, remove_prec=None, prec_mode="iso", min_rel=0.5):
    a = _strip_precursor(to_clean_array(p1, min_rel=min_rel), remove_prec, prec_mode)
    b = _strip_precursor(to_clean_array(p2, min_rel=min_rel), remove_prec, prec_mode)
    if len(a) == 0 or len(b) == 0:
        return np.nan, 0
    # Re-normalize after optional precursor removal
    a[:, 1] = a[:, 1] / a[:, 1].max() * 100.0
    b[:, 1] = b[:, 1] / b[:, 1].max() * 100.0
    cands = []
    for i in range(len(a)):
        for j in range(len(b)):
            if abs(a[i, 0] - b[j, 0]) <= tol:
                cands.append((float(a[i, 1] * b[j, 1]), i, j))
    cands.sort(reverse=True)
    used_a, used_b = set(), set()
    dot, n_match = 0.0, 0
    for prod, i, j in cands:
        if i not in used_a and j not in used_b:
            used_a.add(i)
            used_b.add(j)
            dot += prod
            n_match += 1
    denom = float(np.linalg.norm(a[:, 1]) * np.linalg.norm(b[:, 1]))
    return (dot / denom if denom > 0 else 0.0), n_match


def entropy_sim(p1, p2, tol=0.02, remove_prec=None, prec_mode="iso", min_rel=0.5):
    a = _strip_precursor(to_clean_array(p1, min_rel=min_rel), remove_prec, prec_mode)
    b = _strip_precursor(to_clean_array(p2, min_rel=min_rel), remove_prec, prec_mode)
    if len(a) == 0 or len(b) == 0:
        return np.nan
    try:
        ca = me.clean_spectrum(a, min_ms2_difference_in_da=tol)
        cb = me.clean_spectrum(b, min_ms2_difference_in_da=tol)
        if len(ca) == 0 or len(cb) == 0:
            return np.nan
        return float(me.calculate_unweighted_entropy_similarity(ca, cb, ms2_tolerance_in_da=tol))
    except Exception:
        return np.nan


def write_msp(df, msp_path, polarity="Positive", ce_desc="sHCD", name_prefix="QEHF_Eppendorf"):
    n = 0
    with open(msp_path, "w", encoding="utf-8") as f:
        for _, r in df.iterrows():
            peaks = json.loads(r["consensus_ms2"]) if isinstance(r["consensus_ms2"], str) else r["consensus_ms2"]
            if not peaks:
                continue
            n += 1
            fid = r.get("ms2_id", f"{name_prefix}_{n:05d}")
            pmz = float(r["precursor_mz"])
            rt = float(r["rt_min"])
            tier = r.get("quality_tier", "")
            pur = r.get("precursor_purity", np.nan)
            snr = r.get("ms2_snr", np.nan)
            n_b = r.get("n_batches_ms2", r.get("n_batches", 1))
            batches = r.get("batches_ms2", r.get("batches", ""))
            ce_val = r.get("ce_label", ce_desc)
            f.write(f"NAME: {fid}_mz{pmz:.4f}_RT{rt:.2f}\n")
            f.write(f"PRECURSORMZ: {pmz:.5f}\n")
            f.write(f"RETENTIONTIME: {rt:.3f}\n")
            f.write(f"IONMODE: {polarity}\n")
            f.write("INSTRUMENTTYPE: Orbitrap\n")
            f.write("INSTRUMENT: Thermo Q Exactive HF\n")
            f.write(f"COLLISIONENERGY: {ce_val}\n")
            f.write(
                f"COMMENT: tier={tier};purity={pur};snr={snr};n_sel={r.get('n_sel_scans',0)};"
                f"batches={batches};n_batches={n_b};ms1_fid={r.get('ms1_feature_id','')}\n"
            )
            f.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                f.write(f"{m:.5f} {i:.3f}\n")
            f.write("\n")
    return n
