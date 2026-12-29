import os
import re
import time
import json
import numpy as np
import pandas as pd
import pyopenms as oms
import clr

THERMO_DLL_DIR = os.environ.get("THERMO_RAWFILEREADER_DIR", "").strip()
if not THERMO_DLL_DIR:
    raise RuntimeError(
        "Set the THERMO_RAWFILEREADER_DIR environment variable to the directory containing ThermoFisher.CommonCore.*.dll."
    )
clr.AddReference(os.path.join(THERMO_DLL_DIR, "ThermoFisher.CommonCore.Data.dll"))
clr.AddReference(os.path.join(THERMO_DLL_DIR, "ThermoFisher.CommonCore.RawFileReader.dll"))
from ThermoFisher.CommonCore.RawFileReader import RawFileReaderAdapter
from ThermoFisher.CommonCore.Data.Business import Device


# Nominal window boundaries for stitching (strictly non-overlapping ownership)
# Actual scan ranges have overlaps (e.g. +-5 Da in Pos, +2 Da in Neg mz160-250).
# Each window owns [own_lo, own_hi) for MS1 stitching so boundary features aren't duplicated!
POS_WINDOWS = [
    ("mz160-220",   158.0,  212.0,  158.0,  212.0),   # Note: actual scan stops at 212.0 (212-220 gap)
    ("mz220-270",   220.0,  275.0,  220.0,  270.0),
    ("mz270-350",   265.0,  350.0,  270.0,  347.5),
    ("mz350-450",   345.0,  455.0,  347.5,  450.0),
    ("mz450-550",   445.0,  555.0,  450.0,  550.0),
    ("mz550-650",   545.0,  655.0,  550.0,  650.0),
    ("mz650-750",   645.0,  755.0,  650.0,  750.0),
    ("mz750-850",   745.0,  855.0,  750.0,  850.0),
    ("mz850-950",   845.0,  955.0,  850.0,  950.0),
    ("mz950-1050",  945.0, 1050.0,  950.0, 1047.5),
    ("mz1050-1250",1045.0, 1255.0, 1047.5, 1252.5),
    ("mz1250-1550",1250.0, 1480.0, 1252.5, 1480.0),   # Note: actual scan stops at 1480.0
]

NEG_WINDOWS = [
    ("mz160-250",   160.0,  252.0,  160.0,  251.0),
    ("mz250-350",   250.0,  350.0,  251.0,  350.0),
    ("mz350-450",   350.0,  450.0,  350.0,  450.0),
    ("mz450-550",   450.0,  550.0,  450.0,  550.0),
    ("mz550-650",   550.0,  650.0,  550.0,  650.0),
    ("mz650-750",   650.0,  750.0,  650.0,  750.0),
    ("mz750-950",   750.0,  950.0,  750.0,  950.0),
    ("mz950-1150",  950.0, 1150.0,  950.0, 1150.0),
    ("mz1150-1450",1150.0, 1450.0, 1150.0, 1450.0),
]

POS_WIN_MAP = {w[0]: w for w in POS_WINDOWS}
NEG_WIN_MAP = {w[0]: w for w in NEG_WINDOWS}


def parse_qehf_filename(path):
    bn = os.path.basename(path)
    stem = bn[:-4] if bn.lower().endswith(".raw") else bn
    parts = stem.split("_")
    pol = parts[0]  # Pos or Neg
    sample = parts[1]  # Eppendorf-E27-BX3X or Blank-Solvent
    ms_mode = parts[2]  # MS1 or MS2
    ce_or_res = parts[3]  # Res60K or sHCD15-20-25 or sHCD35-40-45
    win = parts[4]  # FullRange or mz270-350
    date = parts[-1]  # YYYYMMDD

    is_blank = sample.startswith("Blank")
    batch = "Blank"
    if not is_blank:
        m = re.search(r"Eppendorf-(E\d+(?:New)?)-", sample)
        batch = m.group(1) if m else sample

    ce_label = "MS1"
    if "15-20-25" in ce_or_res:
        ce_label = "sHCD20"
    elif "35-40-45" in ce_or_res:
        ce_label = "sHCD40"

    sub_tag = "_".join(parts[5:-1]) if len(parts) > 6 else ""
    return {
        "file": bn,
        "stem": stem,
        "path": path,
        "pol": pol,
        "sample": sample,
        "batch": batch,
        "is_blank": is_blank,
        "ms_mode": ms_mode,
        "ce_or_res": ce_or_res,
        "ce_label": ce_label,
        "window": win,
        "sub_tag": sub_tag,
        "date": date,
    }


def compute_ms1_context_orbitrap(ms1_mzs, ms1_ints, prec_mz, iso_lo=0.5, iso_hi=0.5, iso_center=None):
    """Compute precursor MS1 intensity and isolation window purity (Orbitrap 60K, 10 ppm tol).
    iso_center defaults to prec_mz for backward compatibility; pass actual quadrupole iso_mz
    so purity is evaluated over the true quadrupole isolation window [iso_mz - iso_lo, iso_mz + iso_hi].
    """
    if len(ms1_mzs) == 0:
        return 0.0, np.nan, prec_mz
    center = float(iso_center) if (iso_center is not None and iso_center > 0) else float(prec_mz)
    lo = np.searchsorted(ms1_mzs, center - iso_lo)
    hi = np.searchsorted(ms1_mzs, center + iso_hi)
    if lo >= hi:
        return 0.0, np.nan, prec_mz
    win_mzs = ms1_mzs[lo:hi]
    win_ints = ms1_ints[lo:hi]
    tot_int = float(np.sum(win_ints))
    if tot_int <= 0:
        return 0.0, np.nan, prec_mz
    tol = max(0.005, prec_mz * 10e-6)
    mask_p = np.abs(win_mzs - prec_mz) <= tol
    if np.any(mask_p):
        p_idx = np.where(mask_p)[0]
        best_p = p_idx[np.argmax(win_ints[p_idx])]
        prec_int = float(win_ints[best_p])
        refined_mz = float(win_mzs[best_p])
    else:
        # Fallback: check within 25 ppm in case precursor m/z in filter was slightly off
        tol2 = max(0.010, prec_mz * 25e-6)
        mask_p2 = np.abs(win_mzs - prec_mz) <= tol2
        if np.any(mask_p2):
            p_idx = np.where(mask_p2)[0]
            best_p = p_idx[np.argmax(win_ints[p_idx])]
            prec_int = float(win_ints[best_p])
            refined_mz = float(win_mzs[best_p])
            mask_p = mask_p2
        else:
            prec_int = 0.0
            refined_mz = prec_mz
    # Include z=2 M+1 (+0.5017 Da) isotope if within isolation window
    iso_mask = mask_p | (np.abs(win_mzs - (refined_mz + 0.5017)) <= tol)
    purity = float(np.sum(win_ints[iso_mask]) / tot_int)
    return prec_int, purity, refined_mz


def prewarm_file_cache(path, chunk_mb=8):
    """Sequentially stream file into OS page cache to avoid HDD random-seek penalty."""
    t0 = time.time()
    sz = chunk_mb * 1024 * 1024
    tot = 0
    with open(path, "rb") as fp:
        while True:
            b = fp.read(sz)
            if not b:
                break
            tot += len(b)
    return time.time() - t0, tot


def extract_raw_ms1_and_ms2(
    raw_path,
    rt_min_lo=0.2,
    rt_min_hi=25.0,
    extract_ms1_features=True,
    extract_ms2_scans=True,
    min_snr_ms1=2.0,
    prewarm=True,
):
    """
    Single-pass direct Thermo RawFileReader extraction.
    Uses Orbitrap FT CentroidStream directly (NO re-centroiding).
    Returns (ms1_features_df, ms2_scans_df, meta_dict).
    """
    t0 = time.time()
    info = parse_qehf_filename(raw_path)
    prewarm_sec = 0.0
    if prewarm and extract_ms1_features:
        prewarm_sec, _ = prewarm_file_cache(raw_path)
    raw = RawFileReaderAdapter.FileFactory(raw_path)
    raw.SelectInstrument(Device.MS, 1)
    hdr = raw.RunHeaderEx
    n1, n2 = hdr.FirstSpectrum, hdr.LastSpectrum

    exp = oms.MSExperiment() if extract_ms1_features else None
    ms1_count = 0
    ms2_count = 0
    ms1_in_rt = 0
    ms2_in_rt = 0
    ms1_low_mass = np.nan
    ms1_high_mass = np.nan
    ms1_noises = []
    ms1_ft_res = None

    last_ms1_mzs = np.empty(0, dtype=np.float64)
    last_ms1_ints = np.empty(0, dtype=np.float64)
    last_ms1_sn = -1

    ms2_records = []

    for sn in range(n1, n2 + 1):
        rt_min = float(raw.RetentionTimeFromScanNumber(sn))
        fl = raw.GetFilterForScanNumber(sn)
        ms_ord = int(fl.MSOrder)

        if ms_ord == 1:
            ms1_count += 1
            if np.isnan(ms1_low_mass):
                st = raw.GetScanStatsForScanNumber(sn)
                ms1_low_mass = float(st.LowMass)
                ms1_high_mass = float(st.HighMass)
                tr = raw.GetTrailerExtraInformation(sn)
                for i in range(tr.Length):
                    if "FT Resolution" in tr.Labels[i]:
                        ms1_ft_res = tr.Values[i].strip()
                        break

            if rt_min < rt_min_lo or rt_min > rt_min_hi:
                continue
            ms1_in_rt += 1

            if not extract_ms1_features:
                # Defer reading this MS1 scan until an MS2 scan actually references it
                last_ms1_sn = sn
                last_ms1_mzs = None
                last_ms1_ints = None
                continue

            cs = raw.GetCentroidStream(sn, False)
            if cs is None or cs.Length == 0:
                last_ms1_mzs = np.empty(0, dtype=np.float64)
                last_ms1_ints = np.empty(0, dtype=np.float64)
                last_ms1_sn = sn
                continue

            mzs = np.array(cs.Masses, dtype=np.float64)
            ints = np.array(cs.Intensities, dtype=np.float64)
            noises = np.array(cs.Noises, dtype=np.float64)
            if len(noises) > 0 and (ms1_in_rt % 50 == 1):
                ms1_noises.append(float(np.median(noises)))

            # Keep last MS1 for MS2 precursor context
            last_ms1_mzs = mzs
            last_ms1_ints = ints
            last_ms1_sn = sn

            if extract_ms1_features:
                # Filter out Orbitrap sub-noise centroid artifacts (keep SNR >= min_snr_ms1)
                if min_snr_ms1 > 0 and len(noises) == len(ints):
                    mask = (ints > 0) & (ints >= min_snr_ms1 * noises)
                else:
                    mask = ints > 0
                if np.any(mask):
                    spec = oms.MSSpectrum()
                    spec.setRT(rt_min * 60.0)
                    spec.setMSLevel(1)
                    spec.set_peaks((mzs[mask], ints[mask]))
                    exp.addSpectrum(spec)

        elif ms_ord == 2:
            ms2_count += 1
            if not extract_ms2_scans:
                continue
            if rt_min < rt_min_lo or rt_min > rt_min_hi:
                continue
            ms2_in_rt += 1

            ev = raw.GetScanEventForScanNumber(sn)
            rx = ev.GetReaction(0) if ev.MassCount > 0 else None
            iso_mz = float(rx.PrecursorMass) if rx is not None else 0.0
            iso_w = float(rx.IsolationWidth) if rx is not None else 1.0
            hcd_ev = float(rx.CollisionEnergy) if rx is not None else 0.0

            tr = raw.GetTrailerExtraInformation(sn)
            mono_mz = 0.0
            charge = 0
            hcd_str = ""
            it_ms = np.nan
            for i in range(tr.Length):
                lbl = tr.Labels[i]
                if "Monoisotopic M/Z" in lbl:
                    try:
                        mono_mz = float(tr.Values[i])
                    except Exception:
                        pass
                elif "Charge State" in lbl:
                    try:
                        charge = int(float(tr.Values[i]))
                    except Exception:
                        pass
                elif "HCD Energy:" in lbl:
                    hcd_str = tr.Values[i].strip()
                elif "Ion Injection Time" in lbl:
                    try:
                        it_ms = float(tr.Values[i])
                    except Exception:
                        pass

            # Guard Thermo Monoisotopic M/Z tightly (<= min(0.05 Da, 0.5*iso_w)) to reject false multi-charge -0.33/-0.50 Da jumps
            mono_tol = min(0.05, 0.5 * iso_w)
            pmz_init = mono_mz if (mono_mz > 50.0 and abs(mono_mz - iso_mz) <= mono_tol) else iso_mz
            if last_ms1_mzs is None and last_ms1_sn >= n1:
                cs_p = raw.GetCentroidStream(last_ms1_sn, False)
                if cs_p is not None and cs_p.Length > 0:
                    last_ms1_mzs = np.array(cs_p.Masses, dtype=np.float64)
                    last_ms1_ints = np.array(cs_p.Intensities, dtype=np.float64)
                else:
                    last_ms1_mzs = np.empty(0, dtype=np.float64)
                    last_ms1_ints = np.empty(0, dtype=np.float64)
            ms1_int, purity, refined_mz = compute_ms1_context_orbitrap(
                last_ms1_mzs if last_ms1_mzs is not None else np.empty(0),
                last_ms1_ints if last_ms1_ints is not None else np.empty(0),
                pmz_init, iso_lo=0.5 * iso_w, iso_hi=0.5 * iso_w, iso_center=iso_mz
            )

            cs = raw.GetCentroidStream(sn, False)
            if cs is not None and cs.Length > 0:
                mzs2 = np.array(cs.Masses, dtype=np.float64)
                ints2 = np.array(cs.Intensities, dtype=np.float64)
                noises2 = np.array(cs.Noises, dtype=np.float64)
                pos_mask = ints2 > 0
                mzs2 = mzs2[pos_mask]
                ints2 = ints2[pos_mask]
                noises2 = noises2[pos_mask] if len(noises2) == len(pos_mask) else np.zeros_like(ints2)
                tic = float(np.sum(ints2)) if len(ints2) else 0.0
                bp = float(np.max(ints2)) if len(ints2) else 0.0
                med_noise2 = float(np.median(noises2)) if len(noises2) else 500.0
                snr2 = float(bp / max(med_noise2, 1.0)) if len(ints2) else 0.0
                # Store compact peak list (relative >= 0.2% or SNR >= 2.0, m/z <= pmz + 5)
                if len(ints2) > 0:
                    keep = (mzs2 <= refined_mz + 5.0) & ((ints2 >= 0.002 * bp) | (ints2 >= 2.0 * noises2))
                    peaks = [[round(float(m), 5), round(float(i), 1)] for m, i in zip(mzs2[keep], ints2[keep])]
                else:
                    peaks = []
            else:
                tic, bp, med_noise2, snr2, peaks = 0.0, 0.0, 500.0, 0.0, []

            ms2_records.append({
                "file": info["file"],
                "pol": info["pol"],
                "batch": info["batch"],
                "ce_label": info["ce_label"],
                "window": info["window"],
                "scan_num": sn,
                "parent_ms1_scan": last_ms1_sn,
                "rt_min": round(rt_min, 4),
                "iso_mz": round(iso_mz, 5),
                "mono_mz": round(mono_mz, 5),
                "prec_mz": round(refined_mz, 5),
                "iso_width": round(iso_w, 2),
                "charge": charge,
                "hcd_ev": hcd_ev,
                "hcd_str": hcd_str,
                "it_ms": round(it_ms, 2) if not np.isnan(it_ms) else np.nan,
                "ms1_int": round(ms1_int, 1),
                "purity": round(purity, 4) if not np.isnan(purity) else np.nan,
                "tic": round(tic, 1),
                "base_peak": round(bp, 1),
                "noise_med": round(med_noise2, 1),
                "snr": round(snr2, 2),
                "n_peaks": len(peaks),
                "peaks_json": json.dumps(peaks),
            })

    raw.Dispose()
    t_read = time.time() - t0

    med_ms1_noise = float(np.median(ms1_noises)) if ms1_noises else 1000.0
    ms1_df = pd.DataFrame(columns=["mz", "rt_s", "rt_min", "intensity", "charge", "fwhm_s"])

    t_ff = 0.0
    if extract_ms1_features and exp.size() > 0:
        t1 = time.time()
        exp.updateRanges()
        # Adaptive Orbitrap noise threshold: ~3x median FT noise (typically ~2000-4500 Pos, ~1000-2000 Neg)
        noise_thr = max(1000.0, 2.5 * med_ms1_noise)

        mtd = oms.MassTraceDetection()
        p = mtd.getDefaults()
        p.setValue("mass_error_ppm", 10.0)
        p.setValue("noise_threshold_int", float(noise_thr))
        p.setValue("chrom_peak_snr", 3.0)
        p.setValue("min_trace_length", 3.0)
        p.setValue("quant_method", "area")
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

        rows = []
        for f in fmap:
            fwhm = float(f.getMetaValue("FWHM")) if f.metaValueExists("FWHM") else np.nan
            rows.append((
                float(f.getMZ()),
                float(f.getRT()),
                float(f.getRT() / 60.0),
                float(f.getIntensity()),
                int(f.getCharge()),
                fwhm,
            ))
        ms1_df = pd.DataFrame(rows, columns=["mz", "rt_s", "rt_min", "intensity", "charge", "fwhm_s"])
        t_ff = time.time() - t1

    ms2_df = pd.DataFrame(ms2_records)
    meta = {
        **info,
        "total_scans": n2 - n1 + 1,
        "ms1_scans": ms1_count,
        "ms2_scans": ms2_count,
        "ms1_in_rt": ms1_in_rt,
        "ms2_in_rt": ms2_in_rt,
        "ms1_low_mass": ms1_low_mass,
        "ms1_high_mass": ms1_high_mass,
        "ms1_ft_res": ms1_ft_res,
        "ms1_noise_med": round(med_ms1_noise, 1),
        "n_ms1_features": len(ms1_df),
        "read_sec": round(t_read, 2),
        "prewarm_sec": round(prewarm_sec, 2),
        "ff_sec": round(t_ff, 2),
    }
    return ms1_df, ms2_df, meta


if __name__ == "__main__":
    from pathlib import Path
    _repo = Path(os.environ.get("LIPIDCAT_ROOT", Path(__file__).resolve().parents[2]))
    # Quick benchmark test on cold Neg file (with prewarm) + MS2-only mode
    tests = [
        (str(_repo / "raw_data/Eppendorf/Thermo_QExactive_HF/Neg_Eppendorf-E27-BX3X_MS2_sHCD15-20-25_mz450-550_Rep01_20260103.raw"), True),
        (str(_repo / "raw_data/Eppendorf/Thermo_QExactive_HF/Neg_Eppendorf-E27-BX3X_MS2_sHCD35-40-45_mz450-550_Rep01_20260103.raw"), False),
    ]
    for p, do_ms1 in tests:
        fdf, mdf, meta = extract_raw_ms1_and_ms2(p, extract_ms1_features=do_ms1)
        print(f"[ms1={do_ms1}] {meta['file'][:60]}: prewarm={meta['prewarm_sec']}s, read={meta['read_sec']}s, ff={meta['ff_sec']}s, MS1_feat={meta['n_ms1_features']}, MS2_scans={meta['ms2_in_rt']}")
