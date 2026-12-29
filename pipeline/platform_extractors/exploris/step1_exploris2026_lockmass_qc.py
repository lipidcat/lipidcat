import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import re
import glob
import json
import time
import math
from datetime import datetime
import numpy as np
import pandas as pd

sys.path.insert(0, str(_REPO_ROOT / "pipeline/readers"))
from thermo_exploris_raw_helper import open_raw, get_centroid_arrays

FISHER_DIR = str(_REPO_ROOT / "raw_data/Fisher/Thermo_Exploris240")
AXYGEN_DIR = str(_REPO_ROOT / "raw_data/Axygen/Thermo_Exploris240")
BLANK_DIR = str(_REPO_ROOT / "raw_data/Blanks/Thermo_Exploris240")
OUT_ROOT = str(_REPO_ROOT / "processed_data/exploration/04_v020_multicontainer/exploris_fisher_axygen")
OUT_DIR = os.path.join(OUT_ROOT, "step1_lockmass")
os.makedirs(OUT_DIR, exist_ok=True)

# Clean high-specificity MS1 lock-mass anchors (exact IUPAC monoisotopic m/z).
# Note: PDMS_D16_MNH4 (1202.3345) is intentionally EXCLUDED after Pilot A found a +28.5 ppm isobaric interference.
MS1_ANCHORS = [
    ("Oleamide_MH",          282.279141, "labware", False),
    ("NAH20_1_MH",           310.310441, "labware", False),
    ("PDMS_D4_MNH4",         314.108990, "pdms",    True),
    ("Erucamide_MH",         338.341741, "labware", False),
    ("Erucamide_MNa",        360.323686, "labware", False),
    ("NAH24_1_MH",           366.373041, "labware", False),
    ("PDMS_D5_MH",           371.101233, "pdms",    True),
    ("DEHA_MH",              371.315586, "labware", False),
    ("PDMS_D5_MNH4",         388.127782, "pdms",    True),
    ("PDMS_D6_MH",           445.120025, "pdms",    True),
    ("PDMS_D6_MNH4",         462.146574, "pdms",    True),
    ("PDMS_D7_MH",           519.138817, "pdms",    True),
    ("PDMS_D7_MNH4",         536.165366, "pdms",    True),
    ("PDMS_D8_MH",           593.157609, "pdms",    True),
    ("PDMS_D8_MNH4",         610.184158, "pdms",    True),
    ("Irgafos168_MH",        647.458758, "labware", False),
    ("Alcanox240_MH",        663.453673, "labware", False),
    ("PDMS_D9_MH",           667.176401, "pdms",    True),
    ("Alcanox240_MNH4",      680.480222, "labware", False),
    ("PDMS_D9_MNH4",         684.202950, "pdms",    True),
    ("Alcanox240_MNa",       685.435618, "labware", False),
    ("Alcanox240_ACN_NH4",   721.506771, "labware", False),
    ("PDMS_D10_MH",          741.195193, "pdms",    True),
    ("PDMS_D10_MNH4",        758.221742, "pdms",    True),
    ("PDMS_D11_MNH4",        832.240534, "pdms",    True),
    ("PDMS_D12_MNH4",        906.259326, "pdms",    True),
    ("Irganox1010_MNH4",    1194.817908, "labware", False),
    ("Alcanox240_2MNH4",    1342.926620, "labware", False),
]

# Exact theoretical MS2 fragment ions for independent zero-leak MS1->MS2 validation across all 143 MS2 files
MS2_FRAGMENT_ANCHORS = [
    ("Oleamide_MH", 282.279141, [
        ("Oleamide_mNH3",     265.252591),
        ("Oleamide_mNH3H2O",  247.242027),
    ]),
    ("Erucamide_MH", 338.341741, [
        ("Erucamide_mNH3",    321.315191),
        ("Erucamide_mNH3H2O", 303.304627),
        ("Erucamide_C11H17",  149.132477),
        ("Erucamide_C10H15",  135.116827),
        ("Erucamide_C7H13",    97.101177),
        ("Erucamide_C6H11",    83.085527),
        ("Erucamide_C5H9",     69.069877),
    ]),
    ("DEHA_MH", 371.315586, [
        ("DEHA_C14H27O4",     259.190386),
        ("DEHA_C14H25O3",     241.179821),
        ("DEHA_C6H11O4",      147.065185),
        ("DEHA_C6H9O3",       129.054621),
        ("DEHA_C8H17",        113.132477),
        ("DEHA_C6H7O2",       111.044056),
    ]),
    ("Irgafos168_MH", 647.458758, [
        ("Irgafos_C28H42O2P", 441.291696),
        ("Irgafos_C20H28O3P", 347.177068),
        ("Irgafos_C16H20O3P", 291.114468),
        ("Irgafos_C12H12O3P", 235.051868),
        ("Irgafos_C11H15",    147.116827),
        ("Irgafos_C4H9",       57.069877),
    ]),
    ("Alcanox240_MH", 663.453673, [
        ("Alcanox_C38H56O4P", 607.391073),
        ("Alcanox_C34H48O4P", 551.328473),
        ("Alcanox_C30H40O4P", 495.265873),
        ("Alcanox_C26H32O4P", 439.203273),
        ("Alcanox_C22H24O4P", 383.140673),
        ("Alcanox_C18H16O4P", 327.078073),
        ("Alcanox_C4H9",       57.069877),
    ]),
    ("Alcanox240_MNH4", 680.480222, [
        ("Alcanox_MH",        663.453673),
        ("Alcanox_C38H56O4P", 607.391073),
        ("Alcanox_C34H48O4P", 551.328473),
        ("Alcanox_C30H40O4P", 495.265873),
        ("Alcanox_C26H32O4P", 439.203273),
        ("Alcanox_C22H24O4P", 383.140673),
    ]),
    ("Irganox1010_MNH4", 1194.817908, [
        ("Irganox_731",       731.415360),
        ("Irganox_675",       675.352760),
        ("Irganox_619",       619.290160),
        ("Irganox_563",       563.227560),
        ("Irganox_219",       219.174342),
    ]),
]


def collect_all_raw_files():
    files = []
    for cont, d in [("Fisher", FISHER_DIR), ("Axygen", AXYGEN_DIR), ("Blank-CheviD", BLANK_DIR)]:
        for p in sorted(glob.glob(os.path.join(d, "*.raw"))):
            files.append((cont, p))
    return files


def parse_dotnet_creation_dt(dt_obj):
    s = str(dt_obj).strip()
    # Try .NET DateTime attributes first (exact, locale-independent)
    try:
        dt = datetime(
            int(dt_obj.Year), int(dt_obj.Month), int(dt_obj.Day),
            int(dt_obj.Hour), int(dt_obj.Minute), int(dt_obj.Second)
        )
        return dt.strftime("%Y-%m-%d %H:%M:%S"), dt.timestamp()
    except Exception:
        pass
    for fmt in ("%m/%d/%Y %I:%M:%S %p", "%Y-%m-%d %H:%M:%S", "%m/%d/%Y %H:%M:%S"):
        try:
            dt = datetime.strptime(s, fmt)
            return dt.strftime("%Y-%m-%d %H:%M:%S"), dt.timestamp()
        except Exception:
            continue
    return s, np.nan


def parse_method_ce_info(raw):
    ce_type = ""
    hcd_method = ""
    iso_w_method = np.nan
    has_excl_list = False
    try:
        mtxt = str(raw.GetInstrumentMethod(1) or "")
        m1 = re.search(r"HCD Collision Energy Type\s*=\s*([^\r\n]+)", mtxt)
        if m1:
            ce_type = m1.group(1).strip()
        m2 = re.search(r"HCD Collision Energies\s*\(%\)\s*=\s*([^\r\n]+)", mtxt)
        if not m2:
            m2 = re.search(r"HCD Collision Energy\s*\([^)]*\)\s*=\s*([^\r\n]+)", mtxt)
        if m2:
            hcd_method = m2.group(1).strip()
        m3 = re.search(r"Isolation Window\s*\(m/z\)\s*=\s*([0-9.]+)", mtxt)
        if m3:
            iso_w_method = float(m3.group(1))
        has_excl_list = ("TargetedExclusionMassList" in mtxt)
    except Exception:
        pass
    return ce_type, hcd_method, iso_w_method, has_excl_list


def robust_anchor_cluster(anchor_rows, half_width_ppm=5.0):
    """
    Find the largest consensus cluster of anchor ppm errors within +/- half_width_ppm.
    Breaks ties by highest summed log10(intensity). Returns (clean_rows, med_ppm, mad_ppm).
    """
    if not anchor_rows:
        return [], np.nan, np.nan
    ppms = np.array([r["err_ppm"] for r in anchor_rows], dtype=np.float64)
    weights = np.array([math.log10(max(r["apex_int"], 10.0)) for r in anchor_rows], dtype=np.float64)
    best_mask = None
    best_key = (-1, -1.0)
    for center in ppms:
        mask = np.abs(ppms - center) <= half_width_ppm
        key = (int(mask.sum()), float(weights[mask].sum()))
        if key > best_key:
            best_key = key
            best_mask = mask
    # Refine around median of best cluster
    med = float(np.median(ppms[best_mask]))
    mask2 = np.abs(ppms - med) <= half_width_ppm
    clean_rows = [anchor_rows[i] for i in range(len(anchor_rows)) if mask2[i]]
    clean_ppms = ppms[mask2]
    med_final = float(np.median(clean_ppms))
    mad_final = float(np.median(np.abs(clean_ppms - med_final)))
    return clean_rows, med_final, mad_final


def inspect_single_raw(container, raw_path):
    bn = os.path.basename(raw_path)
    m_dt = re.search(r"_(\d{8})\.raw$", bn)
    acq_date = m_dt.group(1) if m_dt else ""
    mode = "MS2" if "_MS2_" in bn else "MS1"
    m_win = re.search(r"_(mz\d+-\d+|FullRange)_", bn)
    nom_win = m_win.group(1) if m_win else ""
    m_rep = re.search(r"_(R\d+(?:-Excl)?|Rep\d+|T\d+)_\d{8}\.raw$", bn)
    rep_tag = m_rep.group(1) if m_rep else ""
    is_r02_excl = ("-Excl" in bn)

    raw = open_raw(raw_path)
    ms1_anchor_rows = []
    ms2_frag_rows = []
    try:
        creation_iso, creation_ts = parse_dotnet_creation_dt(raw.FileHeader.CreationDate)
        ce_type, hcd_method, iso_w_method, has_excl_list = parse_method_ce_info(raw)

        hdr = raw.RunHeaderEx
        n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
        if n2 < n1 or n2 <= 0:
            meta = {
                "filename": bn, "filepath": raw_path, "container": container, "acq_date": acq_date,
                "creation_iso": creation_iso, "creation_ts": creation_ts,
                "mode": mode, "nom_win": nom_win, "rep_tag": rep_tag, "is_r02_excl": is_r02_excl,
                "has_excl_list_method": has_excl_list,
                "n_scans_total": 0, "n_ms1": 0, "n_ms2": 0,
                "rt_min_start": np.nan, "rt_min_end": np.nan,
                "ms1_mz_low": np.nan, "ms1_mz_high": np.nan,
                "ms1_res": np.nan, "ms2_res": np.nan,
                "hcd_trailer": "", "hcd_method": hcd_method, "ce_type": ce_type,
                "iso_width_da": iso_w_method, "lock_mass_count": 0, "is_empty": True,
                "n_raw_anchors": 0, "n_clean_anchors": 0,
                "raw_med_ppm": np.nan, "clean_med_ppm": np.nan, "clean_mad_ppm": np.nan,
                "n_ms2_frags": 0, "ms2_raw_med_ppm": np.nan,
                "rf226_hits": 0,
            }
            return meta, [], []

        ms1_scans = []
        ms2_scans = []
        first_ms1_ev = ""
        for s in range(n1, n2 + 1):
            ev = raw.GetScanEventStringForScanNumber(s)
            if " ms2 " in ev:
                ms2_scans.append(s)
            elif " ms " in ev:
                ms1_scans.append(s)
                if not first_ms1_ev:
                    first_ms1_ev = ev

        rt_start = float(raw.RetentionTimeFromScanNumber(n1))
        rt_end = float(raw.RetentionTimeFromScanNumber(n2))

        ms1_lo, ms1_hi = np.nan, np.nan
        mr = re.search(r"\[(\d+\.\d+)-(\d+\.\d+)\]", first_ms1_ev)
        if mr:
            ms1_lo, ms1_hi = float(mr.group(1)), float(mr.group(2))

        ms1_res = np.nan
        lm_cnt = 0
        if ms1_scans:
            te1 = raw.GetTrailerExtraInformation(ms1_scans[min(10, len(ms1_scans) - 1)])
            td1 = {k.strip(): v.strip() for k, v in zip(te1.Labels, te1.Values)}
            ms1_res = float(td1.get("FT Resolution:", "0") or 0)
            lm_cnt = int(float(td1.get("Number of Lock Masses:", "0") or 0))

        # 1. MS1 anchor search (+/- 40 ppm captures both ~0 ppm and +18..21 ppm states)
        active_anchors = [a for a in MS1_ANCHORS if (ms1_lo + 1.0) <= a[1] <= (ms1_hi - 1.0)]
        if active_anchors and ms1_scans:
            stride = max(1, len(ms1_scans) // 300)
            sampled_pos = list(range(0, len(ms1_scans), stride))
            best_coarse = {a[0]: (0.0, -1, np.nan, np.nan) for a in active_anchors}

            for idx_p in sampled_pos:
                s = ms1_scans[idx_p]
                rt = float(raw.RetentionTimeFromScanNumber(s))
                if rt < 0.5 or rt > 30.5:
                    continue
                mzs, ints = get_centroid_arrays(raw, s)
                if len(mzs) == 0:
                    continue
                for name, tmz, grp, is_pdms in active_anchors:
                    tol = tmz * 40e-6
                    lo = np.searchsorted(mzs, tmz - tol)
                    hi = np.searchsorted(mzs, tmz + tol)
                    if lo < hi:
                        sub_i = ints[lo:hi]
                        bi = int(np.argmax(sub_i))
                        val = float(sub_i[bi])
                        if val > best_coarse[name][0]:
                            best_coarse[name] = (val, idx_p, float(mzs[lo + bi]), rt)

            # Fine pass around coarse apex (+/- stride scans)
            for name, tmz, grp, is_pdms in active_anchors:
                c_int, c_idx, c_mz, c_rt = best_coarse[name]
                if c_idx < 0 or c_int < 3e4:
                    continue
                lo_i = max(0, c_idx - stride)
                hi_i = min(len(ms1_scans) - 1, c_idx + stride)
                best_apex = (c_int, c_mz, c_rt, ms1_scans[c_idx])
                tol = tmz * 40e-6
                for j in range(lo_i, hi_i + 1):
                    s = ms1_scans[j]
                    mzs, ints = get_centroid_arrays(raw, s)
                    if len(mzs) == 0:
                        continue
                    lo = np.searchsorted(mzs, tmz - tol)
                    hi = np.searchsorted(mzs, tmz + tol)
                    if lo < hi:
                        sub_i = ints[lo:hi]
                        bi = int(np.argmax(sub_i))
                        val = float(sub_i[bi])
                        if val > best_apex[0]:
                            rt = float(raw.RetentionTimeFromScanNumber(s))
                            best_apex = (val, float(mzs[lo + bi]), rt, s)

                apex_int, apex_mz, apex_rt, apex_scan = best_apex
                ppm = (apex_mz - tmz) / tmz * 1e6
                ms1_anchor_rows.append({
                    "filename": bn, "container": container, "acq_date": acq_date,
                    "mode": mode, "nom_win": nom_win, "rep_tag": rep_tag, "ms1_res": ms1_res,
                    "anchor": name, "anchor_group": grp, "is_pdms": is_pdms,
                    "theo_mz": tmz, "obs_mz": apex_mz, "err_ppm": round(ppm, 4),
                    "rt_min": round(apex_rt, 3), "apex_int": round(apex_int, 1),
                    "used_in_cluster": False,
                })

        clean_rows, clean_med, clean_mad = robust_anchor_cluster(ms1_anchor_rows, half_width_ppm=5.0)
        clean_names = set(r["anchor"] for r in clean_rows)
        for r in ms1_anchor_rows:
            if r["anchor"] in clean_names:
                r["used_in_cluster"] = True

        # 2. MS2 metadata, RF226 quick scan (every 10th MS2 scan), and MS2 fragment anchors
        ms2_res = np.nan
        hcd_trailer = ""
        rf226_hits = 0
        if ms2_scans:
            te2 = raw.GetTrailerExtraInformation(ms2_scans[0])
            td2 = {k.strip(): v.strip() for k, v in zip(te2.Labels, te2.Values)}
            ms2_res = float(td2.get("FT Resolution:", "0") or 0)
            hcd_trailer = td2.get("HCD Energy V:", td2.get("HCD Energy:", ""))

            active_m2 = [x for x in MS2_FRAGMENT_ANCHORS if (ms1_lo - 1.0) <= x[1] <= (ms1_hi + 1.0)]
            best_m2_scans = {x[0]: [] for x in active_m2}

            for idx_s, s in enumerate(ms2_scans):
                # Spot-check RF226 artifact (226.78..226.81) on every 10th scan
                need_m2 = False
                matched_pnames = []
                if active_m2:
                    se = raw.GetScanEventForScanNumber(s)
                    iso_mz = float(se.GetReaction(0).PrecursorMass)
                    for pname, pmz, frags in active_m2:
                        if abs(iso_mz - pmz) <= 0.15:
                            matched_pnames.append((pname, iso_mz))
                            need_m2 = True
                if need_m2 or (idx_s % 20 == 0):
                    mzs, ints = get_centroid_arrays(raw, s)
                    if len(mzs) == 0:
                        continue
                    # RF226 check
                    if idx_s % 20 == 0:
                        lo_r = np.searchsorted(mzs, 226.785)
                        hi_r = np.searchsorted(mzs, 226.805)
                        if lo_r < hi_r and np.max(ints[lo_r:hi_r]) >= 5e3:
                            rf226_hits += 1
                    if matched_pnames:
                        bp = float(np.max(ints))
                        if bp >= 5e3:
                            rt = float(raw.RetentionTimeFromScanNumber(s))
                            for pname, iso_mz in matched_pnames:
                                best_m2_scans[pname].append((bp, s, rt, iso_mz, mzs, ints))

            for pname, pmz, frags in active_m2:
                cands = sorted(best_m2_scans[pname], key=lambda x: x[0], reverse=True)[:5]
                if not cands:
                    continue
                best_sc = None
                best_nhits = 0
                for cand in cands:
                    bp, s, rt, iso_mz, mzs, ints = cand
                    nh = 0
                    for fname, fmz in frags:
                        tol = fmz * 40e-6
                        lo = np.searchsorted(mzs, fmz - tol)
                        hi = np.searchsorted(mzs, fmz + tol)
                        if lo < hi and np.max(ints[lo:hi]) >= 2e3:
                            nh += 1
                    if nh > best_nhits:
                        best_nhits = nh
                        best_sc = cand
                if best_sc is None or best_nhits < 2:
                    continue
                bp, s, rt, iso_mz, mzs, ints = best_sc
                for fname, fmz in frags:
                    tol = fmz * 40e-6
                    lo = np.searchsorted(mzs, fmz - tol)
                    hi = np.searchsorted(mzs, fmz + tol)
                    if lo < hi:
                        sub_i = ints[lo:hi]
                        bi = int(np.argmax(sub_i))
                        val = float(sub_i[bi])
                        if val >= 2e3:
                            omz = float(mzs[lo + bi])
                            fppm = (omz - fmz) / fmz * 1e6
                            ms2_frag_rows.append({
                                "filename": bn, "container": container, "acq_date": acq_date,
                                "nom_win": nom_win, "rep_tag": rep_tag, "ms2_res": ms2_res,
                                "precursor_name": pname, "prec_theo_mz": pmz, "iso_mz": round(iso_mz, 5),
                                "scan_num": s, "rt_min": round(rt, 3),
                                "frag_name": fname, "frag_theo_mz": fmz, "frag_obs_mz": omz,
                                "frag_err_ppm": round(fppm, 4), "frag_int": round(val, 1),
                                "frag_rel_pct": round(val / bp * 100.0, 2),
                            })

        raw_ppms = [r["err_ppm"] for r in ms1_anchor_rows]
        fppms = [r["frag_err_ppm"] for r in ms2_frag_rows]
        meta = {
            "filename": bn, "filepath": raw_path, "container": container, "acq_date": acq_date,
            "creation_iso": creation_iso, "creation_ts": creation_ts,
            "mode": mode, "nom_win": nom_win, "rep_tag": rep_tag, "is_r02_excl": is_r02_excl,
            "has_excl_list_method": has_excl_list,
            "n_scans_total": int(n2 - n1 + 1), "n_ms1": len(ms1_scans), "n_ms2": len(ms2_scans),
            "rt_min_start": round(rt_start, 3), "rt_min_end": round(rt_end, 3),
            "ms1_mz_low": ms1_lo, "ms1_mz_high": ms1_hi,
            "ms1_res": ms1_res, "ms2_res": ms2_res,
            "hcd_trailer": hcd_trailer, "hcd_method": hcd_method, "ce_type": ce_type,
            "iso_width_da": iso_w_method, "lock_mass_count": lm_cnt, "is_empty": False,
            "n_raw_anchors": len(ms1_anchor_rows),
            "n_clean_anchors": len(clean_rows),
            "raw_med_ppm": round(float(np.median(raw_ppms)), 4) if raw_ppms else np.nan,
            "clean_med_ppm": round(clean_med, 4) if not np.isnan(clean_med) else np.nan,
            "clean_mad_ppm": round(clean_mad, 4) if not np.isnan(clean_mad) else np.nan,
            "n_ms2_frags": len(ms2_frag_rows),
            "ms2_raw_med_ppm": round(float(np.median(fppms)), 4) if fppms else np.nan,
            "rf226_hits": rf226_hits,
        }
        return meta, ms1_anchor_rows, ms2_frag_rows
    finally:
        raw.Dispose()


def assign_chronological_lockmass(df):
    """
    Sort all 168 files chronologically by creation_ts.
    - Direct lock-mass: files with n_clean_anchors >= 2 and clean_mad_ppm <= 3.5 ppm.
    - Single-anchor consistency check / Fallback: files with <2 clean anchors (e.g. mz150-250, mz850-1500)
      inherit delta_ppm_file from nearest-in-time same-state direct-anchored neighbor (preferring bracketed
      same-state interpolation when left & right direct neighbors agree within <=3.0 ppm; if sitting at a
      jump boundary, use single anchor if present and consistent within <=4.0 ppm of left or right neighbor,
      else flag boundary_ambiguous=True).
    """
    df = df.sort_values(["creation_ts", "filename"]).reset_index(drop=True)
    is_direct = (~df["is_empty"]) & (df["n_clean_anchors"] >= 2) & (df["clean_mad_ppm"] <= 3.5)
    direct_idx = np.where(is_direct.values)[0]

    delta_vals = np.full(len(df), np.nan, dtype=np.float64)
    cal_src = [""] * len(df)
    nearest_fn = [""] * len(df)
    time_gap_min = np.full(len(df), np.nan, dtype=np.float64)
    boundary_ambig = np.zeros(len(df), dtype=bool)

    for i in range(len(df)):
        if df.loc[i, "is_empty"]:
            cal_src[i] = "empty_file"
            continue
        if is_direct.iloc[i]:
            delta_vals[i] = float(df.loc[i, "clean_med_ppm"])
            cal_src[i] = "direct_ms1_ge2_anchors"
            nearest_fn[i] = df.loc[i, "filename"]
            time_gap_min[i] = 0.0
            continue

        # Find nearest direct-anchored neighbor on the left and right in chronological time
        ts_i = float(df.loc[i, "creation_ts"])
        left_pos = direct_idx[direct_idx < i]
        right_pos = direct_idx[direct_idx > i]
        li = int(left_pos[-1]) if len(left_pos) else None
        ri = int(right_pos[0]) if len(right_pos) else None

        n_cl = int(df.loc[i, "n_clean_anchors"])
        single_ppm = float(df.loc[i, "clean_med_ppm"]) if n_cl == 1 else np.nan

        if li is not None and ri is not None:
            dl = float(df.loc[li, "clean_med_ppm"])
            dr = float(df.loc[ri, "clean_med_ppm"])
            dt_l = abs(ts_i - float(df.loc[li, "creation_ts"])) / 60.0
            dt_r = abs(float(df.loc[ri, "creation_ts"]) - ts_i) / 60.0
            if abs(dl - dr) <= 3.0:
                # Same calibration state on both sides -> exact time-weighted interpolation (or single anchor check)
                w_r = dt_l / max(dt_l + dt_r, 1e-6)
                interp = dl * (1.0 - w_r) + dr * w_r
                if n_cl == 1 and abs(single_ppm - interp) <= 3.0:
                    delta_vals[i] = round(single_ppm, 4)
                    cal_src[i] = "direct_1anchor_bracket_verified"
                else:
                    delta_vals[i] = round(interp, 4)
                    cal_src[i] = "fallback_same_state_bracket_interp"
                pick = li if dt_l <= dt_r else ri
                nearest_fn[i] = df.loc[pick, "filename"]
                time_gap_min[i] = round(min(dt_l, dt_r), 1)
            else:
                # Jump boundary between li and ri!
                if n_cl == 1:
                    if abs(single_ppm - dl) <= 4.0 and abs(single_ppm - dr) > 4.0:
                        delta_vals[i] = round(single_ppm, 4)
                        cal_src[i] = "direct_1anchor_resolved_left_state"
                        nearest_fn[i] = df.loc[li, "filename"]
                        time_gap_min[i] = round(dt_l, 1)
                    elif abs(single_ppm - dr) <= 4.0 and abs(single_ppm - dl) > 4.0:
                        delta_vals[i] = round(single_ppm, 4)
                        cal_src[i] = "direct_1anchor_resolved_right_state"
                        nearest_fn[i] = df.loc[ri, "filename"]
                        time_gap_min[i] = round(dt_r, 1)
                    else:
                        pick = li if dt_l <= dt_r else ri
                        delta_vals[i] = float(df.loc[pick, "clean_med_ppm"])
                        cal_src[i] = "fallback_boundary_nearest_ambiguous"
                        nearest_fn[i] = df.loc[pick, "filename"]
                        time_gap_min[i] = round(min(dt_l, dt_r), 1)
                        boundary_ambig[i] = True
                else:
                    pick = li if dt_l <= dt_r else ri
                    delta_vals[i] = float(df.loc[pick, "clean_med_ppm"])
                    cal_src[i] = "fallback_boundary_nearest_ambiguous"
                    nearest_fn[i] = df.loc[pick, "filename"]
                    time_gap_min[i] = round(min(dt_l, dt_r), 1)
                    boundary_ambig[i] = True
        else:
            pick = li if li is not None else ri
            dp = float(df.loc[pick, "clean_med_ppm"])
            dt_p = abs(ts_i - float(df.loc[pick, "creation_ts"])) / 60.0
            if n_cl == 1 and abs(single_ppm - dp) <= 3.0:
                delta_vals[i] = round(single_ppm, 4)
                cal_src[i] = "direct_1anchor_edge_verified"
            else:
                delta_vals[i] = round(dp, 4)
                cal_src[i] = "fallback_nearest_edge"
            nearest_fn[i] = df.loc[pick, "filename"]
            time_gap_min[i] = round(dt_p, 1)

    df["delta_ppm_file"] = np.round(delta_vals, 4)
    df["calibration_source"] = cal_src
    df["nearest_anchor_file"] = nearest_fn
    df["time_gap_min"] = time_gap_min
    df["boundary_ambiguous"] = boundary_ambig
    df["drift_state"] = np.where(
        df["is_empty"], "empty",
        np.where(df["delta_ppm_file"].abs() >= 8.0, "drifted_18_20ppm", "undrifted_0ppm")
    )
    return df


def summarize_err(arr):
    a = np.asarray(arr, dtype=np.float64)
    a = a[~np.isnan(a)]
    if len(a) == 0:
        return {}
    aa = np.abs(a)
    return {
        "n": int(len(a)),
        "median_ppm": round(float(np.median(a)), 3),
        "mae_ppm": round(float(np.mean(aa)), 3),
        "p95_abs_ppm": round(float(np.percentile(aa, 95)), 3),
        "max_abs_ppm": round(float(np.max(aa)), 3),
        "pct_lt_2ppm": round(float(np.mean(aa < 2.0) * 100.0), 2),
        "pct_lt_5ppm": round(float(np.mean(aa < 5.0) * 100.0), 2),
    }


def main():
    t0 = time.time()
    all_files = collect_all_raw_files()
    print(f"Step 1: Scanning ALL {len(all_files)} Exploris Apr 2026 .raw files (sequential HDD I/O)...", flush=True)

    meta_rows = []
    anc_rows = []
    m2_rows = []
    for idx, (cont, path) in enumerate(all_files, 1):
        tf = time.time()
        meta, a1, f2 = inspect_single_raw(cont, path)
        meta_rows.append(meta)
        anc_rows.extend(a1)
        m2_rows.extend(f2)
        if idx % 10 == 0 or idx == len(all_files) or meta["is_empty"]:
            print(
                f"  [{idx:3d}/{len(all_files)}] ({time.time()-tf:4.2f}s | elapsed {time.time()-t0:5.1f}s) "
                f"{cont:12s} {meta['acq_date']} {meta['mode']:3s} {meta['nom_win']:10s} {meta['rep_tag']:8s} | "
                f"MS1={meta['n_ms1']:4d} MS2={meta['n_ms2']:4d} anc={meta['n_clean_anchors']:2d}/{meta['n_raw_anchors']:2d} "
                f"med={meta['clean_med_ppm'] if not pd.isna(meta['clean_med_ppm']) else np.nan:+6.2f} ppm",
                flush=True
            )

    qc_df = pd.DataFrame(meta_rows)
    qc_df = assign_chronological_lockmass(qc_df)
    anc_df = pd.DataFrame(anc_rows)
    m2_df = pd.DataFrame(m2_rows)

    shift_map = dict(zip(qc_df["filename"], qc_df["delta_ppm_file"]))
    state_map = dict(zip(qc_df["filename"], qc_df["drift_state"]))

    # Compute corrected MS1 anchor errors & strict LOOCV across all files with >=2 clean anchors
    loocv_rows = []
    if len(anc_df):
        anc_df["delta_ppm_file"] = anc_df["filename"].map(shift_map)
        anc_df["drift_state"] = anc_df["filename"].map(state_map)
        corr_mz = anc_df["obs_mz"] / (1.0 + anc_df["delta_ppm_file"] * 1e-6)
        anc_df["corr_err_ppm"] = np.round((corr_mz - anc_df["theo_mz"]) / anc_df["theo_mz"] * 1e6, 4)

        for fn, grp in anc_df[anc_df["used_in_cluster"]].groupby("filename", sort=True):
            if len(grp) < 2:
                continue
            g = grp.reset_index(drop=True)
            mzs = g["obs_mz"].values
            tmzs = g["theo_mz"].values
            ppms = g["err_ppm"].values
            for i in range(len(g)):
                mask = np.ones(len(g), dtype=bool)
                mask[i] = False
                p_hat = float(np.median(ppms[mask]))
                cmz = mzs[i] / (1.0 + p_hat * 1e-6)
                cerr = (cmz - tmzs[i]) / tmzs[i] * 1e6
                loocv_rows.append({
                    "filename": fn,
                    "container": g.loc[i, "container"],
                    "acq_date": g.loc[i, "acq_date"],
                    "mode": g.loc[i, "mode"],
                    "nom_win": g.loc[i, "nom_win"],
                    "anchor": g.loc[i, "anchor"],
                    "drift_state": g.loc[i, "drift_state"],
                    "raw_err_ppm": float(ppms[i]),
                    "loocv_corr_ppm": round(cerr, 4),
                })
    loocv_df = pd.DataFrame(loocv_rows)

    # Zero-leak MS1 -> MS2 fragment transfer validation across ALL 143 MS2 files
    if len(m2_df):
        m2_df["delta_ppm_file"] = m2_df["filename"].map(shift_map)
        m2_df["drift_state"] = m2_df["filename"].map(state_map)
        corr_fmz = m2_df["frag_obs_mz"] / (1.0 + m2_df["delta_ppm_file"] * 1e-6)
        m2_df["frag_corr_err_ppm"] = np.round((corr_fmz - m2_df["frag_theo_mz"]) / m2_df["frag_theo_mz"] * 1e6, 4)

        # Attach per-file corrected MS2 median error to qc_df
        m2_med_corr = m2_df.groupby("filename")["frag_corr_err_ppm"].median().round(4).to_dict()
        qc_df["ms2_corr_med_ppm"] = qc_df["filename"].map(m2_med_corr)
    else:
        qc_df["ms2_corr_med_ppm"] = np.nan

    # Add per-file post-correction MS1 anchor MAE & max abs ppm to qc_df
    if len(anc_df):
        clean_anc = anc_df[anc_df["used_in_cluster"]]
        qc_df["ms1_post_mae_ppm"] = qc_df["filename"].map(
            clean_anc.groupby("filename")["corr_err_ppm"].apply(lambda s: round(float(np.mean(np.abs(s))), 4)).to_dict()
        )
        qc_df["ms1_post_max_abs_ppm"] = qc_df["filename"].map(
            clean_anc.groupby("filename")["corr_err_ppm"].apply(lambda s: round(float(np.max(np.abs(s))), 4)).to_dict()
        )

    # Save primary deliverable in OUT_ROOT AND step1_lockmass
    qc_csv_root = os.path.join(OUT_ROOT, "exploris_2026_lockmass_all168_qc.csv")
    qc_df.to_csv(qc_csv_root, index=False)
    qc_df.to_csv(os.path.join(OUT_DIR, "exploris_2026_lockmass_all168_qc.csv"), index=False)
    anc_df.to_csv(os.path.join(OUT_DIR, "exploris_2026_lockmass_ms1_anchors.csv"), index=False)
    loocv_df.to_csv(os.path.join(OUT_DIR, "exploris_2026_lockmass_ms1_loocv.csv"), index=False)
    m2_df.to_csv(os.path.join(OUT_DIR, "exploris_2026_lockmass_ms2_transfer.csv"), index=False)

    # Build summary JSON
    drifted_loocv = loocv_df[loocv_df["drift_state"] == "drifted_18_20ppm"] if len(loocv_df) else pd.DataFrame()
    undrifted_loocv = loocv_df[loocv_df["drift_state"] == "undrifted_0ppm"] if len(loocv_df) else pd.DataFrame()
    drifted_m2 = m2_df[m2_df["drift_state"] == "drifted_18_20ppm"] if len(m2_df) else pd.DataFrame()
    undrifted_m2 = m2_df[m2_df["drift_state"] == "undrifted_0ppm"] if len(m2_df) else pd.DataFrame()

    summary = {
        "runtime_sec": round(time.time() - t0, 1),
        "n_files_total": int(len(qc_df)),
        "n_empty_files": int(qc_df["is_empty"].sum()),
        "by_container_mode": qc_df.groupby(["container", "mode"]).size().to_dict(),
        "by_drift_state": qc_df["drift_state"].value_counts().to_dict(),
        "by_calibration_source": qc_df["calibration_source"].value_counts().to_dict(),
        "n_boundary_ambiguous": int(qc_df["boundary_ambiguous"].sum()),
        "boundary_ambiguous_files": qc_df[qc_df["boundary_ambiguous"]]["filename"].tolist(),
        "ce_types_observed": sorted([x for x in qc_df["ce_type"].dropna().unique().tolist() if x]),
        "hcd_methods_observed": sorted([x for x in qc_df["hcd_method"].dropna().unique().tolist() if x]),
        "hcd_trailers_observed": sorted([x for x in qc_df["hcd_trailer"].dropna().unique().tolist() if x]),
        "r02_excl_summary": {
            "n_files": int(qc_df["is_r02_excl"].sum()),
            "n_empty": int(qc_df[qc_df["is_r02_excl"]]["is_empty"].sum()),
            "n_has_excl_list_method": int(qc_df[qc_df["is_r02_excl"]]["has_excl_list_method"].sum()),
            "ms1_scans_med": float(qc_df[qc_df["is_r02_excl"]]["n_ms1"].median()) if qc_df["is_r02_excl"].any() else 0,
            "ms2_scans_med": float(qc_df[qc_df["is_r02_excl"]]["n_ms2"].median()) if qc_df["is_r02_excl"].any() else 0,
            "drift_states": qc_df[qc_df["is_r02_excl"]]["drift_state"].value_counts().to_dict(),
        },
        "total_rf226_spotcheck_hits": int(qc_df["rf226_hits"].sum()),
        "ms1_loocv_all": {
            "before_raw": summarize_err(loocv_df["raw_err_ppm"]) if len(loocv_df) else {},
            "after_const_ppm": summarize_err(loocv_df["loocv_corr_ppm"]) if len(loocv_df) else {},
        },
        "ms1_loocv_drifted": {
            "before_raw": summarize_err(drifted_loocv["raw_err_ppm"]) if len(drifted_loocv) else {},
            "after_const_ppm": summarize_err(drifted_loocv["loocv_corr_ppm"]) if len(drifted_loocv) else {},
        },
        "ms1_loocv_undrifted": {
            "before_raw": summarize_err(undrifted_loocv["raw_err_ppm"]) if len(undrifted_loocv) else {},
            "after_const_ppm": summarize_err(undrifted_loocv["loocv_corr_ppm"]) if len(undrifted_loocv) else {},
        },
        "ms2_transfer_all": {
            "before_raw": summarize_err(m2_df["frag_err_ppm"]) if len(m2_df) else {},
            "after_ms1_const_ppm": summarize_err(m2_df["frag_corr_err_ppm"]) if len(m2_df) else {},
        },
        "ms2_transfer_drifted": {
            "before_raw": summarize_err(drifted_m2["frag_err_ppm"]) if len(drifted_m2) else {},
            "after_ms1_const_ppm": summarize_err(drifted_m2["frag_corr_err_ppm"]) if len(drifted_m2) else {},
        },
        "ms2_transfer_undrifted": {
            "before_raw": summarize_err(undrifted_m2["frag_err_ppm"]) if len(undrifted_m2) else {},
            "after_ms1_const_ppm": summarize_err(undrifted_m2["frag_corr_err_ppm"]) if len(undrifted_m2) else {},
        },
    }
    # Convert tuple keys in by_container_mode to strings for JSON
    summary["by_container_mode"] = {f"{k[0]}_{k[1]}": int(v) for k, v in summary["by_container_mode"].items()}

    with open(os.path.join(OUT_DIR, "step1_lockmass_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== STEP 1 COMPLETE ({time.time()-t0:.1f}s) ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)
    if qc_df["boundary_ambiguous"].any():
        print("\nBOUNDARY AMBIGUOUS FILES (inspect!):", flush=True)
        cols = ["creation_iso", "container", "nom_win", "rep_tag", "n_clean_anchors", "clean_med_ppm", "delta_ppm_file", "calibration_source"]
        print(qc_df[qc_df["boundary_ambiguous"]][cols].to_string(), flush=True)


if __name__ == "__main__":
    main()
