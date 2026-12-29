import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import re
import glob
import time
import json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from thermo_exploris_raw_helper import open_raw, get_centroid_arrays

RAW_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Thermo_Exploris240")
BLANK_DIR = str(_REPO_ROOT / "raw_data/Blanks/Thermo_Exploris240")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris/step1_inventory_qc")
os.makedirs(OUT_DIR, exist_ok=True)

# Exact monoisotopic theoretical m/z for known ubiquitous Eppendorf anchors
POS_ANCHORS = [
    ("Oleamide_MH",        282.279141, 1.0, 25.0),
    ("Erucamide_MH",       338.341741, 1.0, 25.0),
    ("NAH24_1_MH",         366.373041, 1.0, 25.0),
    ("Irgafos168_MH",      647.458758, 5.0, 26.0),
    ("Alcanox240_MH",      663.453673, 5.0, 26.0),
    ("Alcanox240_MNH4",    680.480222, 5.0, 26.0),
    ("Irganox1010_MNH4",  1194.817908, 5.0, 26.0),
    ("Irgafos168_2MNa",   1315.892146, 5.0, 26.0),
    ("Alcanox240_2MNH4",  1342.926620, 5.0, 26.0),
]

NEG_ANCHORS = [
    ("FA16_0_M-H",         255.232954, 1.0, 25.0),
    ("FA18_0_M-H",         283.264254, 1.0, 25.0),
    ("C11LAS_M-H",         311.168640, 0.5, 20.0),
    ("DBSA_M-H",           325.184290, 0.5, 20.0),
    ("FA16_0_2M-H",        511.473184, 1.0, 25.0),
    ("FA18_0_2M-H",        567.535784, 1.0, 25.0),
    ("Irganox1010_M-H",   1175.776810, 5.0, 26.0),
]


def parse_filename(bn):
    # Examples:
    # Pos_Eppendorf-E27-BX_MS1_Res120K_mz219-510_Rep01_20241115.raw
    # Pos_Eppendorf-E27-BX_MS2_sHCD30-40-50_mz220-500_B01_20241117.raw
    # Neg_Eppendorf-E27-BX_MS2_sHCD30-40-50_mz500-750_B02-T210305_20241127.raw
    # Pos_Blank-CheviD_MS1_Res90K_FullRange_Rep01_20260422.raw
    pol = "Pos" if bn.startswith("Pos_") else ("Neg" if bn.startswith("Neg_") else "Unk")
    m_batch = re.search(r"Eppendorf-(E\d+)", bn)
    batch = m_batch.group(1) if m_batch else ("Blank-CheviD" if "Blank-CheviD" in bn else "Other")
    mode = "MS2" if "_MS2_" in bn else ("MS1" if "_MS1_" in bn else "Unk")
    m_res = re.search(r"Res(\d+K(?:-[^_]+)?)", bn)
    nom_res = m_res.group(1) if m_res else ("sHCD30-40-50" if "sHCD30-40-50" in bn else ("HCD-ddMS2" if "HCD-ddMS2" in bn else ""))
    m_win = re.search(r"mz(\d+-\d+)", bn)
    nom_win = m_win.group(1) if m_win else ("FullRange" if "FullRange" in bn else "")
    m_date = re.search(r"_(\d{8})\.raw$", bn)
    acq_date = m_date.group(1) if m_date else ""
    m_rep = re.search(r"_(Rep\d+|Again|B\d+(?:-T\d+)?|R\d+)_\d{8}\.raw$", bn)
    rep_tag = m_rep.group(1) if m_rep else ""
    return {
        "filename": bn,
        "polarity": pol,
        "batch": batch,
        "mode": mode,
        "nom_res_or_ce": nom_res,
        "nom_window": nom_win,
        "rep_tag": rep_tag,
        "acq_date": acq_date,
    }


def inspect_file(path, check_anchors=True):
    bn = os.path.basename(path)
    meta = parse_filename(bn)
    meta["file_size_mb"] = round(os.path.getsize(path) / (1024 * 1024), 2)

    raw = open_raw(path)
    try:
        hdr = raw.RunHeaderEx
        n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
        meta["is_error"] = bool(raw.IsError)
        meta["n_spectra"] = max(0, n2 - n1 + 1) if n2 >= n1 and n2 > 0 else 0
        meta["is_empty"] = (meta["n_spectra"] == 0)

        if meta["is_empty"]:
            meta.update({
                "n_ms1": 0, "n_ms2": 0,
                "rt_start_min": np.nan, "rt_end_min": np.nan,
                "ms1_mz_low": np.nan, "ms1_mz_high": np.nan,
                "ms1_res": np.nan, "ms2_res": np.nan,
                "ms2_iso_width": np.nan, "hcd_energy": "",
                "lock_mass_count": np.nan,
                "anchor_hits": 0, "median_ppm": np.nan,
                "anchor_details": "{}",
            })
            return meta, []

        meta["rt_start_min"] = round(float(hdr.StartTime), 3)
        meta["rt_end_min"] = round(float(hdr.EndTime), 3)

        # Count MS1/MS2 scans and get MS1 scan indices (fast via GetScanEventStringForScanNumber)
        ms1_scans = []
        first_ms1 = None
        first_ms2 = None
        n_ms2 = 0
        for s in range(n1, n2 + 1):
            ev = raw.GetScanEventStringForScanNumber(s)
            if " ms2 " in ev:
                n_ms2 += 1
                if first_ms2 is None:
                    first_ms2 = (s, ev)
            elif " ms " in ev:
                ms1_scans.append(s)
                if first_ms1 is None:
                    first_ms1 = (s, ev)

        meta["n_ms1"] = len(ms1_scans)
        meta["n_ms2"] = n_ms2

        # Parse actual MS1 scan range and resolution
        ms1_lo, ms1_hi = np.nan, np.nan
        ms1_res, ms2_res, iso_w, hcd_e, lm_cnt = np.nan, np.nan, np.nan, "", np.nan
        if first_ms1 is not None:
            m_rng = re.search(r"\[(\d+\.\d+)-(\d+\.\d+)\]", first_ms1[1])
            if m_rng:
                ms1_lo, ms1_hi = float(m_rng.group(1)), float(m_rng.group(2))
            te = raw.GetTrailerExtraInformation(first_ms1[0])
            td = {k.strip(): v.strip() for k, v in zip(te.Labels, te.Values)}
            if td.get("FT Resolution:"):
                ms1_res = float(td["FT Resolution:"])
            if td.get("Number of Lock Masses:"):
                lm_cnt = int(float(td["Number of Lock Masses:"]))

        if first_ms2 is not None:
            te2 = raw.GetTrailerExtraInformation(first_ms2[0])
            td2 = {k.strip(): v.strip() for k, v in zip(te2.Labels, te2.Values)}
            if td2.get("FT Resolution:"):
                ms2_res = float(td2["FT Resolution:"])
            hcd_e = td2.get("HCD Energy V:", td2.get("HCD Energy:", ""))
            try:
                se2 = raw.GetScanEventForScanNumber(first_ms2[0])
                iso_w = float(se2.GetReaction(0).IsolationWidth)
            except Exception:
                pass

        meta["ms1_mz_low"] = ms1_lo
        meta["ms1_mz_high"] = ms1_hi
        meta["ms1_res"] = ms1_res
        meta["ms2_res"] = ms2_res
        meta["ms2_iso_width"] = iso_w
        meta["hcd_energy"] = hcd_e
        meta["lock_mass_count"] = lm_cnt

        anchor_rows = []
        anchor_details = {}
        if check_anchors and len(ms1_scans) > 0 and not np.isnan(ms1_lo):
            anchors = POS_ANCHORS if meta["polarity"] == "Pos" else NEG_ANCHORS
            active_anchors = [a for a in anchors if (ms1_lo + 1.0) <= a[1] <= (ms1_hi - 1.0)]
            if active_anchors:
                # Coarse pass: ~450 MS1 scans across the run
                stride = max(1, len(ms1_scans) // 450)
                sampled_idx = list(range(0, len(ms1_scans), stride))
                best_coarse = {a[0]: (0.0, -1, np.nan, np.nan) for a in active_anchors}

                for idx_pos in sampled_idx:
                    s = ms1_scans[idx_pos]
                    rt = float(raw.RetentionTimeFromScanNumber(s))
                    mzs, ints = get_centroid_arrays(raw, s)
                    if len(mzs) == 0:
                        continue
                    for name, tmz, rt_lo, rt_hi in active_anchors:
                        if rt < rt_lo or rt > rt_hi:
                            continue
                        tol = tmz * 25e-6  # +/- 25 ppm search window
                        lo = np.searchsorted(mzs, tmz - tol)
                        hi = np.searchsorted(mzs, tmz + tol)
                        if lo < hi:
                            sub_i = ints[lo:hi]
                            bi = int(np.argmax(sub_i))
                            val = float(sub_i[bi])
                            if val > best_coarse[name][0]:
                                best_coarse[name] = (val, idx_pos, float(mzs[lo + bi]), rt)

                # Fine pass around each coarse hit (+/- stride scans) to nail exact apex
                for name, tmz, rt_lo, rt_hi in active_anchors:
                    c_int, c_idx, c_mz, c_rt = best_coarse[name]
                    if c_idx < 0 or c_int < 1e4:
                        continue
                    lo_i = max(0, c_idx - stride)
                    hi_i = min(len(ms1_scans) - 1, c_idx + stride)
                    best_apex = (c_int, c_mz, c_rt, ms1_scans[c_idx])
                    tol = tmz * 25e-6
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
                    anchor_details[name] = {
                        "obs_mz": round(apex_mz, 6),
                        "ppm": round(ppm, 3),
                        "rt_min": round(apex_rt, 3),
                        "apex_int": round(apex_int, 1),
                    }
                    anchor_rows.append({
                        "filename": bn,
                        "polarity": meta["polarity"],
                        "batch": meta["batch"],
                        "mode": meta["mode"],
                        "acq_date": meta["acq_date"],
                        "ms1_res": ms1_res,
                        "anchor": name,
                        "theo_mz": tmz,
                        "obs_mz": apex_mz,
                        "err_ppm": ppm,
                        "rt_min": apex_rt,
                        "apex_int": apex_int,
                        "apex_scan": apex_scan,
                    })

        ppms = [r["err_ppm"] for r in anchor_rows]
        meta["anchor_hits"] = len(anchor_rows)
        meta["median_ppm"] = round(float(np.median(ppms)), 3) if ppms else np.nan
        meta["anchor_details"] = json.dumps(anchor_details)
        return meta, anchor_rows
    finally:
        raw.Dispose()


def main():
    t0 = time.time()
    raw_files = sorted(glob.glob(os.path.join(RAW_DIR, "*.raw")))
    blank_files = sorted(glob.glob(os.path.join(BLANK_DIR, "*.raw")))
    print(f"Step 1: Inventorying {len(raw_files)} Exploris Eppendorf .raw + {len(blank_files)} Apr-2026 Blank .raw...", flush=True)

    inv_rows = []
    all_anchors = []
    for i, p in enumerate(raw_files, 1):
        tf = time.time()
        m, arows = inspect_file(p, check_anchors=True)
        m["dataset_group"] = "Eppendorf_Nov2024"
        inv_rows.append(m)
        all_anchors.extend(arows)
        if i % 15 == 0 or i == len(raw_files) or m["is_empty"]:
            print(f"  [{i:3d}/{len(raw_files)}] ({time.time()-tf:4.2f}s) {m['filename'][:55]:55s} "
                  f"MS1={m['n_ms1']:5d} MS2={m['n_ms2']:4d} empty={m['is_empty']} hits={m['anchor_hits']} med_ppm={m['median_ppm']}", flush=True)

    # Also inventory the 17 Apr 2026 blanks (header only + anchor check) to document blank incompatibility honestly
    blank_inv = []
    for p in blank_files:
        m, _ = inspect_file(p, check_anchors=False)
        m["dataset_group"] = "Blank_CheviD_Apr2026"
        blank_inv.append(m)

    inv_df = pd.DataFrame(inv_rows)
    blank_df = pd.DataFrame(blank_inv)
    anc_df = pd.DataFrame(all_anchors)

    inv_df.to_csv(os.path.join(OUT_DIR, "exploris_136_inventory.csv"), index=False)
    inv_df.to_parquet(os.path.join(OUT_DIR, "exploris_136_inventory.parquet"), index=False)
    blank_df.to_csv(os.path.join(OUT_DIR, "exploris_17_blanks_apr2026_inventory.csv"), index=False)
    anc_df.to_csv(os.path.join(OUT_DIR, "exploris_per_file_mass_qc.csv"), index=False)

    print(f"\n=== STEP 1 SUMMARY ({time.time()-t0:.1f}s) ===")
    print(f"Total Eppendorf .raw: {len(inv_df)} | Empty (0 scans): {inv_df['is_empty'].sum()}")
    if inv_df["is_empty"].sum() > 0:
        print("Empty files:", inv_df[inv_df["is_empty"]]["filename"].tolist())
    print("\nCounts by polarity / batch / mode / nom_res_or_ce / acq_date:")
    print(inv_df.groupby(["polarity", "batch", "mode", "nom_res_or_ce", "acq_date"]).size().to_string())

    print("\nMass-error QC summary by polarity + mode + acq_date:")
    if len(anc_df) > 0:
        grp = anc_df.groupby(["polarity", "mode", "acq_date"])["err_ppm"].agg(["count", "median", "mean", "std", "min", "max"])
        print(grp.to_string())
        print("\nAnchor RT & ppm summary across all Eppendorf files:")
        agrp = anc_df.groupby(["polarity", "anchor"]).agg(
            n=("err_ppm", "count"),
            med_ppm=("err_ppm", "median"),
            sd_ppm=("err_ppm", "std"),
            med_rt=("rt_min", "median"),
            sd_rt=("rt_min", "std"),
            min_rt=("rt_min", "min"),
            max_rt=("rt_min", "max"),
            med_int=("apex_int", "median"),
        )
        print(agrp.to_string())


if __name__ == "__main__":
    main()
