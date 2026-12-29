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
import numpy as np
import pandas as pd

sys.path.insert(0, str(_REPO_ROOT / "pipeline/readers"))
from thermo_exploris_raw_helper import open_raw, get_centroid_arrays

FISHER_DIR = str(_REPO_ROOT / "raw_data/Fisher/Thermo_Exploris240")
AXYGEN_DIR = str(_REPO_ROOT / "raw_data/Axygen/Thermo_Exploris240")
BLANK_DIR = str(_REPO_ROOT / "raw_data/Blanks/Thermo_Exploris240")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/03_pilot_feasibility/exploris_2026_lockmass")
os.makedirs(OUT_DIR, exist_ok=True)

# Exact IUPAC monoisotopic masses for ubiquitous plastic/labware + ambient PDMS lock-mass anchors
# Format: (name, exact_mz, anchor_group, is_ambient_pdms)
MS1_ANCHORS = [
    ("Oleamide_MH",          282.279141, "labware", False),
    ("NAH20_1_MH",           310.310441, "labware", False),
    ("Erucamide_MH",         338.341741, "labware", False),
    ("Erucamide_MNa",        360.323686, "labware", False),
    ("NAH24_1_MH",           366.373041, "labware", False),
    ("DEHA_MH",              371.315586, "labware", False),
    ("PDMS_D5_MH",           371.101233, "pdms",    True),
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
    ("PDMS_D10_MNH4",        758.221742, "pdms",    True),
    ("PDMS_D12_MNH4",        906.259326, "pdms",    True),
    ("Irganox1010_MNH4",    1194.817908, "labware", False),
    ("PDMS_D16_MNH4",       1202.334494, "pdms",    True),
    ("Alcanox240_2MNH4",    1342.926620, "labware", False),
]

# Exact theoretical MS2 fragment ions for key precursors (to verify MS2 drift & MS1->MS2 correction transfer)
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


def select_pilot_panel():
    """Select a balanced ~28-file panel covering ALL 8 acquisition dates (20260421..29), Fisher + Axygen + Blank-CheviD, MS1 & MS2."""
    panel = []

    def add_if_exists(container, path):
        if os.path.exists(path) and (container, path) not in panel:
            panel.append((container, path))

    # 1. FullRange MS1 files spanning Apr 22, 26, 27 across Fisher, Axygen, Blank-CheviD & Res60K/90K/120K
    ms1_picks = [
        ("Blank-CheviD", os.path.join(BLANK_DIR, "Pos_Blank-CheviD_MS1_Res90K_FullRange_Rep01_20260422.raw")),
        ("Blank-CheviD", os.path.join(BLANK_DIR, "Pos_Blank-CheviD_MS1_Res90K_FullRange_Rep04_20260422.raw")),
        ("Fisher", os.path.join(FISHER_DIR, "Pos_Fisher-BX_MS1_Res120K-VarRes_FullRange_Rep01_20260422.raw")),
        ("Fisher", os.path.join(FISHER_DIR, "Pos_Fisher-BX_MS1_Res90K-VarRes_FullRange_Rep01_20260422.raw")),
        ("Fisher", os.path.join(FISHER_DIR, "Pos_Fisher-BX_MS1_Res60K-VarRes_FullRange_Rep01_20260422.raw")),
        ("Fisher", os.path.join(FISHER_DIR, "Pos_Fisher-BX_MS1_Res120K-1p5uL_FullRange_Rep01_20260426.raw")),
        ("Fisher", os.path.join(FISHER_DIR, "Pos_Fisher-BX_MS1_Res90K-1uL_FullRange_Rep01_20260426.raw")),
        ("Axygen", os.path.join(AXYGEN_DIR, "Pos_Axygen-BX_MS1_Res120K-1uL-VarRes_FullRange_Rep01_20260426.raw")),
        ("Axygen", os.path.join(AXYGEN_DIR, "Pos_Axygen-BX_MS1_Res90K-1uL-VarRes_FullRange_Rep01_20260426.raw")),
        ("Axygen", os.path.join(AXYGEN_DIR, "Pos_Axygen-BX_MS1_Res120K-1uL-VarRes_FullRange_T135243_20260427.raw")),
        ("Axygen", os.path.join(AXYGEN_DIR, "Pos_Axygen-BX_MS1_Res90K-1uL_FullRange_Rep01_20260427.raw")),
    ]
    for c, p in ms1_picks:
        add_if_exists(c, p)

    # 2. MS2 files covering ALL 8 acquisition days (20260421..20260429) & key anchor windows
    #    Pick mz250-350, mz550-650, mz650-750 on representative days + mz350-450 & mz1150-1250 on drifted days
    ms2_specs = [
        # Undrifted & bimodal early days (Apr 21, 22, 23, 24)
        ("Fisher", FISHER_DIR, "20260421", ["mz250-350", "mz550-650", "mz650-750"]),
        ("Fisher", FISHER_DIR, "20260422", ["mz250-350", "mz650-750"]),
        ("Fisher", FISHER_DIR, "20260423", ["mz250-350", "mz650-750"]),
        ("Fisher", FISHER_DIR, "20260424", ["mz250-350", "mz550-650", "mz650-750"]),
        # Drifted late days (Apr 26, 27, 28, 29) across BOTH Fisher & Axygen
        ("Axygen", AXYGEN_DIR, "20260426", ["mz250-350", "mz550-650", "mz650-750", "mz1150-1250"]),
        ("Fisher", FISHER_DIR, "20260427", ["mz250-350", "mz350-450", "mz650-750"]),
        ("Axygen", AXYGEN_DIR, "20260427", ["mz250-350", "mz350-450"]),
        ("Fisher", FISHER_DIR, "20260428", ["mz250-350", "mz550-650", "mz650-750"]),
        ("Axygen", AXYGEN_DIR, "20260428", ["mz650-750", "mz1150-1250"]),
        ("Fisher", FISHER_DIR, "20260429", ["mz250-350", "mz650-750"]),
        ("Axygen", AXYGEN_DIR, "20260429", ["mz550-650", "mz650-750"]),
    ]
    for cont, d, dt, wins in ms2_specs:
        for w in wins:
            hits = sorted(glob.glob(os.path.join(d, f"*_MS2_*_{w}_*_{dt}.raw")))
            if hits:
                add_if_exists(cont, hits[0])

    return panel


def analyze_file(container, raw_path):
    bn = os.path.basename(raw_path)
    m_dt = re.search(r"_(\d{8})\.raw$", bn)
    acq_date = m_dt.group(1) if m_dt else ""
    mode = "MS2" if "_MS2_" in bn else "MS1"
    m_win = re.search(r"_(mz\d+-\d+|FullRange)_", bn)
    nom_win = m_win.group(1) if m_win else ""
    m_rep = re.search(r"_(R\d+(?:-Excl)?|Rep\d+|T\d+)_\d{8}\.raw$", bn)
    rep_tag = m_rep.group(1) if m_rep else ""

    raw = open_raw(raw_path)
    ms1_anchor_rows = []
    rt_profile_rows = []
    ms2_frag_rows = []
    try:
        hdr = raw.RunHeaderEx
        n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
        if n2 < n1 or n2 == 0:
            return {"filename": bn, "is_empty": True}, [], [], []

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

        ms1_lo, ms1_hi = np.nan, np.nan
        mr = re.search(r"\[(\d+\.\d+)-(\d+\.\d+)\]", first_ms1_ev)
        if mr:
            ms1_lo, ms1_hi = float(mr.group(1)), float(mr.group(2))

        te1 = raw.GetTrailerExtraInformation(ms1_scans[min(10, len(ms1_scans) - 1)])
        td1 = {k.strip(): v.strip() for k, v in zip(te1.Labels, te1.Values)}
        ms1_res = float(td1.get("FT Resolution:", "0") or 0)
        lm_cnt = int(float(td1.get("Number of Lock Masses:", "0") or 0))
        creation_dt = str(raw.FileHeader.CreationDate)

        active_anchors = [a for a in MS1_ANCHORS if (ms1_lo + 1.0) <= a[1] <= (ms1_hi - 1.0)]

        # 1. Sample MS1 scans (~350 scans across run) to find exact apex of each anchor AND track RT-resolved PDMS drift!
        stride = max(1, len(ms1_scans) // 350)
        sampled_pos = list(range(0, len(ms1_scans), stride))
        best_coarse = {a[0]: (0.0, -1, np.nan, np.nan) for a in active_anchors}
        # Track ambient PDMS ions across RT bins (every 2 min) to check within-run RT drift & bimodality!
        pdms_anchors = [a for a in active_anchors if a[3]]
        per_scan_ppms = []

        for idx_p in sampled_pos:
            s = ms1_scans[idx_p]
            rt = float(raw.RetentionTimeFromScanNumber(s))
            if rt < 0.5 or rt > 30.5:
                continue
            mzs, ints = get_centroid_arrays(raw, s)
            if len(mzs) == 0:
                continue
            for name, tmz, grp, is_pdms in active_anchors:
                tol = tmz * 40e-6  # +/- 40 ppm captures both 0 and +20 ppm cleanly
                lo = np.searchsorted(mzs, tmz - tol)
                hi = np.searchsorted(mzs, tmz + tol)
                if lo < hi:
                    sub_i = ints[lo:hi]
                    bi = int(np.argmax(sub_i))
                    val = float(sub_i[bi])
                    omz = float(mzs[lo + bi])
                    if val > best_coarse[name][0]:
                        best_coarse[name] = (val, idx_p, omz, rt)
                    if is_pdms and val >= 5e4:
                        ppm = (omz - tmz) / tmz * 1e6
                        rt_profile_rows.append({
                            "filename": bn, "container": container, "acq_date": acq_date,
                            "mode": mode, "anchor": name, "theo_mz": tmz,
                            "rt_min": round(rt, 3), "obs_mz": omz, "err_ppm": round(ppm, 3),
                            "intensity": round(val, 1),
                        })
                        per_scan_ppms.append(ppm)

        # Fine pass around each coarse apex (+/- stride scans) for exact MS1 apex centroid!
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
            })

        # 2. If MS2 file, check MS2 fragment mass accuracy for our known precursors!
        ms2_res = np.nan
        hcd_str = ""
        if ms2_scans:
            te2 = raw.GetTrailerExtraInformation(ms2_scans[0])
            td2 = {k.strip(): v.strip() for k, v in zip(te2.Labels, te2.Values)}
            ms2_res = float(td2.get("FT Resolution:", "0") or 0)
            hcd_str = td2.get("HCD Energy V:", td2.get("HCD Energy:", ""))

            # Filter MS2 fragment anchors whose precursor falls inside this file's MS1 window
            active_m2 = [x for x in MS2_FRAGMENT_ANCHORS if (ms1_lo - 1.0) <= x[1] <= (ms1_hi + 1.0)]
            if active_m2:
                # Track top-3 strongest MS2 scans per matching precursor
                best_m2_scans = {x[0]: [] for x in active_m2}
                for s in ms2_scans:
                    se = raw.GetScanEventForScanNumber(s)
                    iso_mz = float(se.GetReaction(0).PrecursorMass)
                    for pname, pmz, frags in active_m2:
                        if abs(iso_mz - pmz) <= 0.15:
                            mzs, ints = get_centroid_arrays(raw, s)
                            if len(mzs) == 0:
                                continue
                            bp = float(np.max(ints))
                            if bp < 5e3:
                                continue
                            rt = float(raw.RetentionTimeFromScanNumber(s))
                            best_m2_scans[pname].append((bp, s, rt, iso_mz, mzs, ints))

                for pname, pmz, frags in active_m2:
                    cands = sorted(best_m2_scans[pname], key=lambda x: x[0], reverse=True)[:5]
                    if not cands:
                        continue
                    # Pick best scan that actually matches >=2 theoretical fragments within +/-40 ppm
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

        ppms = [r["err_ppm"] for r in ms1_anchor_rows]
        fppms = [r["frag_err_ppm"] for r in ms2_frag_rows]
        # Check bimodality within run (both near 0 ppm and near +19 ppm in RT profile!)
        n_near0 = sum(1 for x in per_scan_ppms if -5.0 <= x <= 5.0)
        n_high = sum(1 for x in per_scan_ppms if 12.0 <= x <= 28.0)
        bimodal_within = (n_near0 >= 5 and n_high >= 5)

        file_meta = {
            "filename": bn, "container": container, "acq_date": acq_date,
            "mode": mode, "nom_win": nom_win, "rep_tag": rep_tag,
            "creation_date": creation_dt,
            "n_ms1": len(ms1_scans), "n_ms2": len(ms2_scans),
            "ms1_mz_low": ms1_lo, "ms1_mz_high": ms1_hi,
            "ms1_res": ms1_res, "ms2_res": ms2_res, "hcd_energy": hcd_str,
            "lock_mass_count": lm_cnt, "is_empty": False,
            "n_ms1_anchors": len(ms1_anchor_rows),
            "ms1_med_ppm": round(float(np.median(ppms)), 3) if ppms else np.nan,
            "ms1_iqr_ppm": round(float(np.percentile(ppms, 75) - np.percentile(ppms, 25)), 3) if len(ppms) >= 3 else np.nan,
            "ms1_min_ppm": round(float(np.min(ppms)), 3) if ppms else np.nan,
            "ms1_max_ppm": round(float(np.max(ppms)), 3) if ppms else np.nan,
            "n_pdms_rt_pts": len(per_scan_ppms),
            "pdms_near0_cnt": n_near0, "pdms_high_cnt": n_high,
            "bimodal_within_run": bool(bimodal_within),
            "n_ms2_frags": len(ms2_frag_rows),
            "ms2_med_ppm": round(float(np.median(fppms)), 3) if fppms else np.nan,
        }
        return file_meta, ms1_anchor_rows, rt_profile_rows, ms2_frag_rows
    finally:
        raw.Dispose()


def run_loocv_models(ms1_anc_df, ms2_frag_df):
    """
    Evaluate 3 lock-mass recalibration models via strict Leave-One-Anchor-Out Cross-Validation (LOOCV):
      1. Constant_ppm: mz_corr = mz_obs / (1 + med_ppm * 1e-6)
      2. Linear_mz:    ppm_hat(mz) = a + b * mz
      3. Sqrt_mz:      ppm_hat(mz) = a + b * sqrt(mz)  (exact Orbitrap frequency-offset physics)
    And evaluate zero-leak MS1->MS2 transfer: apply MS1-derived Constant_ppm shift directly to MS2 fragments!
    """
    loocv_rows = []
    file_model_rows = []

    for fn, grp in ms1_anc_df.groupby("filename", sort=True):
        # Drop any obvious wrong-peak outlier >12 ppm away from file median (e.g. an isobaric interference)
        med0 = float(grp["err_ppm"].median())
        clean = grp[np.abs(grp["err_ppm"] - med0) <= 10.0].reset_index(drop=True)
        n = len(clean)
        if n < 2:
            continue

        mzs = clean["obs_mz"].values
        tmzs = clean["theo_mz"].values
        ppms = clean["err_ppm"].values
        # Slope diagnostics on FullRange files (n >= 5)
        slope_mz = np.nan
        r2_mz = np.nan
        slope_sqrt = np.nan
        r2_sqrt = np.nan
        if n >= 5 and (mzs.max() - mzs.min()) >= 300.0:
            c_lin = np.polyfit(mzs, ppms, 1)
            pred_lin = np.polyval(c_lin, mzs)
            ss_tot = np.sum((ppms - np.mean(ppms)) ** 2)
            r2_mz = float(1.0 - np.sum((ppms - pred_lin) ** 2) / max(ss_tot, 1e-9))
            slope_mz = float(c_lin[0] * 1000.0)  # ppm per 1000 Da

            sq = np.sqrt(mzs)
            c_sq = np.polyfit(sq, ppms, 1)
            pred_sq = np.polyval(c_sq, sq)
            r2_sqrt = float(1.0 - np.sum((ppms - pred_sq) ** 2) / max(ss_tot, 1e-9))
            slope_sqrt = float(c_sq[0])

        for i in range(n):
            mask = np.ones(n, dtype=bool)
            mask[i] = False
            tr_mz = mzs[mask]
            tr_ppm = ppms[mask]
            q_mz = mzs[i]
            q_tmz = tmzs[i]
            q_raw_ppm = ppms[i]

            # Model 1: Constant ppm (robust median)
            p_const = float(np.median(tr_ppm))
            mz_c1 = q_mz / (1.0 + p_const * 1e-6)
            err_c1 = (mz_c1 - q_tmz) / q_tmz * 1e6

            # Model 2 & 3 require >=4 training anchors spanning >=250 Da (else NaN so we don't overfit narrow windows)
            if mask.sum() >= 4 and (tr_mz.max() - tr_mz.min()) >= 250.0:
                c2 = np.polyfit(tr_mz, tr_ppm, 1)
                p_lin = float(np.polyval(c2, q_mz))
                mz_c2 = q_mz / (1.0 + p_lin * 1e-6)
                err_c2 = (mz_c2 - q_tmz) / q_tmz * 1e6

                c3 = np.polyfit(np.sqrt(tr_mz), tr_ppm, 1)
                p_sq = float(np.polyval(c3, math.sqrt(q_mz)))
                mz_c3 = q_mz / (1.0 + p_sq * 1e-6)
                err_c3 = (mz_c3 - q_tmz) / q_tmz * 1e6
            else:
                err_c2 = np.nan
                err_c3 = np.nan

            loocv_rows.append({
                "filename": fn,
                "container": clean.loc[i, "container"],
                "acq_date": clean.loc[i, "acq_date"],
                "mode": clean.loc[i, "mode"],
                "nom_win": clean.loc[i, "nom_win"],
                "anchor": clean.loc[i, "anchor"],
                "theo_mz": q_tmz,
                "raw_err_ppm": round(q_raw_ppm, 4),
                "loocv_const_ppm": round(err_c1, 4),
                "loocv_linear_ppm": round(err_c2, 4) if not np.isnan(err_c2) else np.nan,
                "loocv_sqrt_ppm": round(err_c3, 4) if not np.isnan(err_c3) else np.nan,
                "is_drifted_file": bool(abs(med0) >= 8.0),
            })

        file_model_rows.append({
            "filename": fn, "container": clean.loc[0, "container"], "acq_date": clean.loc[0, "acq_date"],
            "mode": clean.loc[0, "mode"], "nom_win": clean.loc[0, "nom_win"],
            "n_clean_anchors": n, "med_raw_ppm": round(med0, 3),
            "slope_ppm_per_1000Da": round(slope_mz, 3) if not np.isnan(slope_mz) else np.nan,
            "r2_linear_mz": round(r2_mz, 3) if not np.isnan(r2_mz) else np.nan,
            "slope_sqrt_mz": round(slope_sqrt, 4) if not np.isnan(slope_sqrt) else np.nan,
            "r2_sqrt_mz": round(r2_sqrt, 3) if not np.isnan(r2_sqrt) else np.nan,
        })

    loocv_df = pd.DataFrame(loocv_rows)
    fmod_df = pd.DataFrame(file_model_rows)

    # Zero-leak MS1 -> MS2 correction transfer!
    ms1_shift_by_file = {}
    for fn, grp in ms1_anc_df.groupby("filename"):
        med0 = float(grp["err_ppm"].median())
        clean = grp[np.abs(grp["err_ppm"] - med0) <= 10.0]
        if len(clean) >= 1:
            ms1_shift_by_file[fn] = float(clean["err_ppm"].median())

    m2_out = ms2_frag_df.copy()
    if len(m2_out) > 0:
        m2_out["ms1_lockmass_shift_ppm"] = m2_out["filename"].map(ms1_shift_by_file)
        m2_out["is_drifted_file"] = m2_out["ms1_lockmass_shift_ppm"].abs() >= 8.0
        corr_mz = m2_out["frag_obs_mz"] / (1.0 + m2_out["ms1_lockmass_shift_ppm"] * 1e-6)
        m2_out["frag_corr_err_ppm"] = np.round((corr_mz - m2_out["frag_theo_mz"]) / m2_out["frag_theo_mz"] * 1e6, 4)

    return loocv_df, fmod_df, m2_out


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
        "pct_lt_2ppm": round(float(np.mean(aa < 2.0) * 100.0), 1),
        "pct_lt_5ppm": round(float(np.mean(aa < 5.0) * 100.0), 1),
    }


def main():
    t0 = time.time()
    panel = select_pilot_panel()
    print(f"Pilot A: Running Exploris Apr 2026 Lock-Mass Validation on {len(panel)} representative .raw files...", flush=True)

    fmeta_rows = []
    ms1_anc_rows = []
    rt_prof_rows = []
    ms2_frag_rows = []

    for i, (cont, p) in enumerate(panel, 1):
        tf = time.time()
        fm, a1, rtp, f2 = analyze_file(cont, p)
        fmeta_rows.append(fm)
        ms1_anc_rows.extend(a1)
        rt_prof_rows.extend(rtp)
        ms2_frag_rows.extend(f2)
        print(f"  [{i:2d}/{len(panel)}] ({time.time()-tf:4.2f}s) {cont:12s} {fm.get('acq_date','')} {fm.get('mode',''):3s} "
              f"{fm.get('nom_win',''):10s} | MS1_anc={fm.get('n_ms1_anchors',0):2d} med={fm.get('ms1_med_ppm',np.nan):+6.2f} ppm | "
              f"MS2_frags={fm.get('n_ms2_frags',0):2d} med={fm.get('ms2_med_ppm',np.nan):+6.2f} ppm | bimod={fm.get('bimodal_within_run',False)}", flush=True)

    fmeta_df = pd.DataFrame(fmeta_rows)
    ms1_anc_df = pd.DataFrame(ms1_anc_rows)
    rt_prof_df = pd.DataFrame(rt_prof_rows)
    ms2_frag_df = pd.DataFrame(ms2_frag_rows)

    loocv_df, fmod_df, ms2_eval_df = run_loocv_models(ms1_anc_df, ms2_frag_df)

    # Check within-run RT drift (linear slope of PDMS ppm vs RT in each FullRange file)
    rt_drift_rows = []
    for fn, grp in rt_prof_df.groupby("filename"):
        if len(grp) < 10:
            continue
        med_p = float(grp["err_ppm"].median())
        c = grp[np.abs(grp["err_ppm"] - med_p) <= 8.0]
        if len(c) < 10:
            continue
        slope_rt = float(np.polyfit(c["rt_min"].values, c["err_ppm"].values, 1)[0])  # ppm per min
        rt_drift_rows.append({
            "filename": fn, "container": c["container"].iloc[0], "acq_date": c["acq_date"].iloc[0],
            "mode": c["mode"].iloc[0], "n_pdms_pts": len(c),
            "med_ppm": round(float(c["err_ppm"].median()), 3),
            "sd_ppm": round(float(c["err_ppm"].std()), 3),
            "rt_slope_ppm_per_min": round(slope_rt, 4),
            "drift_across_25min_ppm": round(slope_rt * 25.0, 3),
        })
    rt_drift_df = pd.DataFrame(rt_drift_rows)

    # Save all CSV deliverables
    fmeta_df.to_csv(os.path.join(OUT_DIR, "pilot_panel_file_drift_summary.csv"), index=False)
    ms1_anc_df.to_csv(os.path.join(OUT_DIR, "pilot_ms1_anchor_measurements.csv"), index=False)
    rt_prof_df.to_csv(os.path.join(OUT_DIR, "pilot_within_run_pdms_rt_profile.csv"), index=False)
    rt_drift_df.to_csv(os.path.join(OUT_DIR, "pilot_within_run_rt_drift_slopes.csv"), index=False)
    loocv_df.to_csv(os.path.join(OUT_DIR, "pilot_ms1_loocv_recalibration.csv"), index=False)
    fmod_df.to_csv(os.path.join(OUT_DIR, "pilot_ms1_mz_dependence_models.csv"), index=False)
    ms2_eval_df.to_csv(os.path.join(OUT_DIR, "pilot_ms2_drift_and_transfer.csv"), index=False)

    # Aggregate summary JSON
    drifted_m1 = loocv_df[loocv_df["is_drifted_file"]]
    undrifted_m1 = loocv_df[~loocv_df["is_drifted_file"]]
    full_drifted_m1 = drifted_m1[drifted_m1["loocv_linear_ppm"].notna()]

    drifted_m2 = ms2_eval_df[ms2_eval_df["is_drifted_file"]] if len(ms2_eval_df) else pd.DataFrame()
    undrifted_m2 = ms2_eval_df[~ms2_eval_df["is_drifted_file"]] if len(ms2_eval_df) else pd.DataFrame()

    summary = {
        "runtime_sec": round(time.time() - t0, 1),
        "n_panel_files": len(fmeta_df),
        "dates_covered": sorted(fmeta_df["acq_date"].unique().tolist()),
        "n_drifted_files_ge8ppm": int((fmeta_df["ms1_med_ppm"].abs() >= 8.0).sum()),
        "n_undrifted_files_lt8ppm": int((fmeta_df["ms1_med_ppm"].abs() < 8.0).sum()),
        "n_bimodal_within_run": int(fmeta_df["bimodal_within_run"].sum()),
        "within_run_25min_drift_med_abs_ppm": round(float(rt_drift_df["drift_across_25min_ppm"].abs().median()), 3) if len(rt_drift_df) else np.nan,
        "ms1_loocv_all_files": {
            "before_raw": summarize_err(loocv_df["raw_err_ppm"]),
            "after_constant_ppm": summarize_err(loocv_df["loocv_const_ppm"]),
        },
        "ms1_loocv_drifted_files": {
            "before_raw": summarize_err(drifted_m1["raw_err_ppm"]),
            "after_constant_ppm": summarize_err(drifted_m1["loocv_const_ppm"]),
        },
        "ms1_loocv_undrifted_files": {
            "before_raw": summarize_err(undrifted_m1["raw_err_ppm"]),
            "after_constant_ppm": summarize_err(undrifted_m1["loocv_const_ppm"]),
        },
        "ms1_loocv_fullrange_drifted_model_comparison": {
            "before_raw": summarize_err(full_drifted_m1["raw_err_ppm"]),
            "constant_ppm": summarize_err(full_drifted_m1["loocv_const_ppm"]),
            "linear_mz": summarize_err(full_drifted_m1["loocv_linear_ppm"]),
            "sqrt_mz": summarize_err(full_drifted_m1["loocv_sqrt_ppm"]),
        },
        "ms2_transfer_all_files": {
            "before_raw": summarize_err(ms2_eval_df["frag_err_ppm"]) if len(ms2_eval_df) else {},
            "after_ms1_const_ppm": summarize_err(ms2_eval_df["frag_corr_err_ppm"]) if len(ms2_eval_df) else {},
        },
        "ms2_transfer_drifted_files": {
            "before_raw": summarize_err(drifted_m2["frag_err_ppm"]) if len(drifted_m2) else {},
            "after_ms1_const_ppm": summarize_err(drifted_m2["frag_corr_err_ppm"]) if len(drifted_m2) else {},
        },
        "ms2_transfer_undrifted_files": {
            "before_raw": summarize_err(undrifted_m2["frag_err_ppm"]) if len(undrifted_m2) else {},
            "after_ms1_const_ppm": summarize_err(undrifted_m2["frag_corr_err_ppm"]) if len(undrifted_m2) else {},
        },
    }
    with open(os.path.join(OUT_DIR, "pilot_lockmass_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== PILOT A SUMMARY ({time.time()-t0:.1f}s) ===")
    print("\nDate-by-date drift overview:")
    print(fmeta_df.groupby(["acq_date", "container", "mode"]).agg(
        n=("filename", "count"),
        med_ms1_ppm=("ms1_med_ppm", "median"),
        min_ms1_ppm=("ms1_med_ppm", "min"),
        max_ms1_ppm=("ms1_med_ppm", "max"),
        med_ms2_ppm=("ms2_med_ppm", "median"),
    ).to_string())
    print("\nLOOCV & MS2 Transfer Summary JSON:")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
