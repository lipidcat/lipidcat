"""
Phase 1B (Step 1): Direct Thermo RawFileReader Extraction & Caching for
QE HF Jan 2026 Fisher (25 .raw), Axygen (6 .raw), and Same-Day D01 Pos Blanks (5 .raw).

- Direct Orbitrap FT GetCentroidStream + Marshal.Copy (zero re-centroiding, fast .NET copy)
- Thermo Monoisotopic M/Z guard: accept mono_mz ONLY if |mono_mz - iso_mz| <= 0.5 * iso_width
- Real MS1 isolation window purity (including z=2 M+1 +0.5017 Da isotope)
- Exact PyOpenMS MassTraceDetection + ElutionPeakDetection + FeatureFindingMetabo params
  identical to QE HF Eppendorf Stage B (thermo_qehf_raw_io.py)
- Sequential disk I/O friendly, cached per file for instant re-runs.

Outputs:
  processed_data/exploration/04_v020_multicontainer/qehf_fisher_axygen/cache/
"""

import os
import sys
import json
import time
import glob
import numpy as np
import pandas as pd
import pyopenms as oms
import clr

from pathlib import Path

THERMO_DLL_DIR = os.environ.get("THERMO_RAWFILEREADER_DIR", "").strip()
if not THERMO_DLL_DIR:
    raise RuntimeError(
        "Set the THERMO_RAWFILEREADER_DIR environment variable to the directory containing ThermoFisher.CommonCore.*.dll."
    )
clr.AddReference(os.path.join(THERMO_DLL_DIR, "ThermoFisher.CommonCore.Data.dll"))
clr.AddReference(os.path.join(THERMO_DLL_DIR, "ThermoFisher.CommonCore.RawFileReader.dll"))
from ThermoFisher.CommonCore.RawFileReader import RawFileReaderAdapter
from ThermoFisher.CommonCore.Data.Business import Device
from System.Runtime.InteropServices import Marshal
from System import IntPtr

_REPO_ROOT = Path(os.environ.get("LIPIDCAT_ROOT", Path(__file__).resolve().parents[3]))
sys.path.insert(0, str(_REPO_ROOT / "pipeline/readers"))
from thermo_qehf_raw_io import compute_ms1_context_orbitrap, prewarm_file_cache

OUT_ROOT = str(_REPO_ROOT / "processed_data/exploration/04_v020_multicontainer/qehf_fisher_axygen")
CACHE_MS1 = os.path.join(OUT_ROOT, "cache", "ms1_features")
CACHE_MS2 = os.path.join(OUT_ROOT, "cache", "ms2_scans")
META_CSV = os.path.join(OUT_ROOT, "cache", "file_metadata.csv")
os.makedirs(CACHE_MS1, exist_ok=True)
os.makedirs(CACHE_MS2, exist_ok=True)


def dotnet_double_to_np(arr):
    if arr is None:
        return np.empty(0, dtype=np.float64)
    n = arr.Length
    if n == 0:
        return np.empty(0, dtype=np.float64)
    out = np.empty(n, dtype=np.float64)
    Marshal.Copy(arr, 0, IntPtr(out.ctypes.data), n)
    return out


def dotnet_single_to_np(arr):
    if arr is None:
        return np.empty(0, dtype=np.float32)
    n = arr.Length
    if n == 0:
        return np.empty(0, dtype=np.float32)
    out = np.empty(n, dtype=np.float32)
    Marshal.Copy(arr, 0, IntPtr(out.ctypes.data), n)
    return out


def cs_to_np(cs):
    """Fast Marshal.Copy extraction of Masses, Intensities, Noises (all System.Double[]) from Thermo CentroidStream."""
    if cs is None or cs.Length == 0:
        e = np.empty(0, dtype=np.float64)
        return e, e, e
    mzs = dotnet_double_to_np(cs.Masses)
    ints = dotnet_double_to_np(cs.Intensities)
    noises = dotnet_double_to_np(cs.Noises)
    return mzs, ints, noises


def parse_fa_filename(path, container_override=None):
    bn = os.path.basename(path)
    stem = bn[:-4] if bn.lower().endswith(".raw") else bn
    parts = stem.split("_")
    pol = parts[0]          # Pos
    sample = parts[1]       # Fisher-BX, Axygen-BX, Blank-Solvent
    ms_mode = parts[2]      # MS1 or MS2
    ce_or_res = parts[3]    # Res60K, sHCD15-20-25, sHCD35-40-45
    win = parts[4]          # FullRange, mz158-212, ...
    date = parts[-1]        # 20260101 / 20260102
    sub_tag = "_".join(parts[5:-1]) if len(parts) > 6 else ""

    is_blank = sample.startswith("Blank")
    if container_override:
        container = container_override
    elif is_blank:
        container = "Blank_D01"
    elif "Fisher" in sample:
        container = "Fisher"
    elif "Axygen" in sample:
        container = "Axygen"
    else:
        container = sample

    ce_label = "MS1"
    if "15-20-25" in ce_or_res:
        ce_label = "sHCD20"
    elif "35-40-45" in ce_or_res:
        ce_label = "sHCD40"

    return {
        "file": bn,
        "stem": stem,
        "path": path,
        "pol": pol,
        "container": container,
        "sample": sample,
        "is_blank": is_blank,
        "ms_mode": ms_mode,
        "ce_or_res": ce_or_res,
        "ce_label": ce_label,
        "window": win,
        "sub_tag": sub_tag,
        "date": date,
    }


def extract_one_raw(raw_path, info, rt_min_lo=0.2, rt_min_hi=25.0, min_snr_ms1=2.0):
    t0 = time.time()
    prewarm_sec, _ = prewarm_file_cache(raw_path)
    raw = RawFileReaderAdapter.FileFactory(raw_path)
    raw.SelectInstrument(Device.MS, 1)
    hdr = raw.RunHeaderEx
    n1, n2 = hdr.FirstSpectrum, hdr.LastSpectrum
    creation_date = str(raw.FileHeader.CreationDate)

    extract_ms2 = (info["ms_mode"] == "MS2")
    exp = oms.MSExperiment()

    ms1_count = 0
    ms2_count = 0
    ms1_in_rt = 0
    ms2_in_rt = 0
    ms1_low_mass = np.nan
    ms1_high_mass = np.nan
    ms1_noises = []
    ms1_ft_res = None
    ms1_tic_sum = 0.0
    n_mono_guarded_fallback = 0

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

            cs = raw.GetCentroidStream(sn, False)
            mzs, ints, noises = cs_to_np(cs)
            if len(mzs) == 0:
                last_ms1_mzs = mzs
                last_ms1_ints = ints
                last_ms1_sn = sn
                continue

            if len(noises) > 0 and (ms1_in_rt % 50 == 1):
                ms1_noises.append(float(np.median(noises)))
            ms1_tic_sum += float(np.sum(ints))

            last_ms1_mzs = mzs
            last_ms1_ints = ints
            last_ms1_sn = sn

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
            if not extract_ms2 or rt_min < rt_min_lo or rt_min > rt_min_hi:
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

            # Guard Thermo Monoisotopic M/Z: accept ONLY if inside quadrupole isolation window (+-0.5*iso_w)
            if mono_mz > 50.0 and abs(mono_mz - iso_mz) <= 0.5 * iso_w:
                pmz_init = mono_mz
            else:
                pmz_init = iso_mz
                if mono_mz > 50.0:
                    n_mono_guarded_fallback += 1

            ms1_int, purity, refined_mz = compute_ms1_context_orbitrap(
                last_ms1_mzs, last_ms1_ints, pmz_init,
                iso_lo=0.5 * iso_w, iso_hi=0.5 * iso_w
            )

            cs2 = raw.GetCentroidStream(sn, False)
            mzs2, ints2, noises2 = cs_to_np(cs2)
            if len(mzs2) > 0:
                pos_mask = ints2 > 0
                mzs2 = mzs2[pos_mask]
                ints2 = ints2[pos_mask]
                noises2 = noises2[pos_mask] if len(noises2) == len(pos_mask) else np.zeros_like(ints2)
                tic = float(np.sum(ints2)) if len(ints2) else 0.0
                bp = float(np.max(ints2)) if len(ints2) else 0.0
                med_noise2 = float(np.median(noises2)) if len(noises2) else 500.0
                snr2 = float(bp / max(med_noise2, 1.0)) if len(ints2) else 0.0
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
                "container": info["container"],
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
    if exp.size() > 0:
        t1 = time.time()
        exp.updateRanges()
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
                float(f.getMZ()), float(f.getRT()), float(f.getRT() / 60.0),
                float(f.getIntensity()), int(f.getCharge()), fwhm
            ))
        ms1_df = pd.DataFrame(rows, columns=["mz", "rt_s", "rt_min", "intensity", "charge", "fwhm_s"])
        t_ff = time.time() - t1

    ms2_df = pd.DataFrame(ms2_records)
    meta = {
        **info,
        "creation_date": creation_date,
        "total_scans": n2 - n1 + 1,
        "ms1_scans": ms1_count,
        "ms2_scans": ms2_count,
        "ms1_in_rt": ms1_in_rt,
        "ms2_in_rt": ms2_in_rt,
        "ms1_low_mass": ms1_low_mass,
        "ms1_high_mass": ms1_high_mass,
        "ms1_ft_res": ms1_ft_res,
        "ms1_noise_med": round(med_ms1_noise, 1),
        "ms1_tic_mean": round(ms1_tic_sum / max(ms1_in_rt, 1), 1),
        "n_ms1_features": len(ms1_df),
        "n_mono_guarded_fallback": n_mono_guarded_fallback,
        "read_sec": round(t_read, 2),
        "prewarm_sec": round(prewarm_sec, 2),
        "ff_sec": round(t_ff, 2),
    }
    return ms1_df, ms2_df, meta


def main():
    t_all = time.time()
    raw_files = []
    # 5 same-day D01 Pos blanks (2026-01-01..02)
    for p in sorted(glob.glob(str(_REPO_ROOT / "raw_data/Blanks/Thermo_QExactive_HF/Pos_Blank-Solvent_MS1_Res60K_FullRange_D01-*.raw"))):
        raw_files.append((p, "Blank_D01"))
    # 25 Fisher Pos .raw (2026-01-02)
    for p in sorted(glob.glob(str(_REPO_ROOT / "raw_data/Fisher/Thermo_QExactive_HF/*.raw"))):
        raw_files.append((p, "Fisher"))
    # 6 Axygen Pos .raw (2026-01-02)
    for p in sorted(glob.glob(str(_REPO_ROOT / "raw_data/Axygen/Thermo_QExactive_HF/*.raw"))):
        raw_files.append((p, "Axygen"))

    print(f"=== Phase 1B QE HF Extraction: {len(raw_files)} total .raw files ===", flush=True)
    assert len(raw_files) == 36, f"Expected 36 files (5 Blank_D01 + 25 Fisher + 6 Axygen), got {len(raw_files)}"

    existing_meta = {}
    if os.path.exists(META_CSV):
        old_df = pd.read_csv(META_CSV)
        for _, r in old_df.iterrows():
            existing_meta[r["stem"]] = r.to_dict()

    metas = []
    for idx, (p, cont) in enumerate(raw_files, 1):
        info = parse_fa_filename(p, container_override=cont)
        stem = info["stem"]
        ms1_pq = os.path.join(CACHE_MS1, f"{stem}.parquet")
        ms2_pq = os.path.join(CACHE_MS2, f"{stem}.parquet")
        need_ms2 = (info["ms_mode"] == "MS2")

        if stem in existing_meta and os.path.exists(ms1_pq) and (not need_ms2 or os.path.exists(ms2_pq)):
            metas.append(existing_meta[stem])
            print(f"  [{idx:2d}/36] CACHED {info['file']}", flush=True)
            continue

        ms1_df, ms2_df, meta = extract_one_raw(p, info)
        ms1_df.to_parquet(ms1_pq, index=False)
        if need_ms2:
            ms2_df.to_parquet(ms2_pq, index=False)
        metas.append(meta)
        pd.DataFrame(metas).to_csv(META_CSV, index=False)
        print(
            f"  [{idx:2d}/36] {cont:9s} | {info['ce_label']:6s} | {info['window']:11s} | "
            f"MS1={meta['n_ms1_features']:5d} | MS2={meta['ms2_in_rt']:5d} (guard={meta['n_mono_guarded_fallback']:3d}) | "
            f"read={meta['read_sec']:.1f}s ff={meta['ff_sec']:.1f}s",
            flush=True,
        )

    meta_df = pd.DataFrame(metas)
    meta_df.to_csv(META_CSV, index=False)
    print(f"\nAll 36 files cached in {time.time() - t_all:.1f}s -> {META_CSV}", flush=True)


if __name__ == "__main__":
    main()
