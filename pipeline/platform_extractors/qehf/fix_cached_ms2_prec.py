import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import json
import time
import glob
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from thermo_qehf_raw_io import (
    RawFileReaderAdapter, Device, compute_ms1_context_orbitrap
)

BASE_OUT = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf")
CACHE_MS2 = os.path.join(BASE_OUT, "cache", "ms2_scans")
META_CSV = os.path.join(BASE_OUT, "cache", "file_metadata.csv")


def main():
    """
    Post-pass fix for cached MS2 scans where Thermo's Monoisotopic M/Z was outside +-0.5*iso_width.
    Re-reads ONLY the affected parent MS1 scan(s) and MS2 scan(s) from the original .raw file,
    recomputing prec_mz, ms1_int, purity, and peaks_json anchored on iso_mz.
    """
    t0 = time.time()
    meta_df = pd.read_csv(META_CSV).set_index("stem")
    parquets = sorted(glob.glob(os.path.join(CACHE_MS2, "*.parquet")))
    print(f"Scanning {len(parquets)} cached MS2 files for out-of-window Monoisotopic M/Z...", flush=True)

    total_scans = 0
    total_fixed = 0
    files_fixed = 0

    for pq in parquets:
        stem = os.path.basename(pq)[:-8]
        df = pd.read_parquet(pq)
        if len(df) == 0:
            continue
        total_scans += len(df)
        bad_mask = (df["mono_mz"] > 50.0) & (np.abs(df["mono_mz"] - df["iso_mz"]) > np.minimum(0.05, 0.5 * df["iso_width"]))
        n_bad = int(bad_mask.sum())
        if n_bad == 0:
            continue

        raw_path = meta_df.loc[stem, "path"]
        raw = RawFileReaderAdapter.FileFactory(raw_path)
        raw.SelectInstrument(Device.MS, 1)

        bad_idxs = df.index[bad_mask].tolist()
        for idx in bad_idxs:
            sn = int(df.at[idx, "scan_num"])
            psn = int(df.at[idx, "parent_ms1_scan"])
            iso_mz = float(df.at[idx, "iso_mz"])
            iso_w = float(df.at[idx, "iso_width"])

            # Recompute MS1 context around iso_mz
            if psn > 0:
                cs_p = raw.GetCentroidStream(psn, False)
                if cs_p is not None and cs_p.Length > 0:
                    m1 = np.array(cs_p.Masses, dtype=np.float64)
                    i1 = np.array(cs_p.Intensities, dtype=np.float64)
                else:
                    m1, i1 = np.empty(0), np.empty(0)
            else:
                m1, i1 = np.empty(0), np.empty(0)

            ms1_int, purity, refined_mz = compute_ms1_context_orbitrap(
                m1, i1, iso_mz, iso_lo=0.5 * iso_w, iso_hi=0.5 * iso_w, iso_center=iso_mz
            )

            # Re-extract MS2 peaks clipped to refined_mz + 5.0 (in case old mono_mz was lower and clipped true precursor!)
            cs2 = raw.GetCentroidStream(sn, False)
            if cs2 is not None and cs2.Length > 0:
                mzs2 = np.array(cs2.Masses, dtype=np.float64)
                ints2 = np.array(cs2.Intensities, dtype=np.float64)
                noises2 = np.array(cs2.Noises, dtype=np.float64)
                pos_mask = ints2 > 0
                mzs2 = mzs2[pos_mask]
                ints2 = ints2[pos_mask]
                noises2 = noises2[pos_mask] if len(noises2) == len(pos_mask) else np.zeros_like(ints2)
                bp = float(np.max(ints2)) if len(ints2) else 0.0
                keep = (mzs2 <= refined_mz + 5.0) & ((ints2 >= 0.002 * bp) | (ints2 >= 2.0 * noises2))
                peaks = [[round(float(m), 5), round(float(i), 1)] for m, i in zip(mzs2[keep], ints2[keep])]
            else:
                peaks = []

            df.at[idx, "prec_mz"] = round(refined_mz, 5)
            df.at[idx, "ms1_int"] = round(ms1_int, 1)
            df.at[idx, "purity"] = round(purity, 4) if not np.isnan(purity) else np.nan
            df.at[idx, "n_peaks"] = len(peaks)
            df.at[idx, "peaks_json"] = json.dumps(peaks)

        raw.Dispose()
        df.to_parquet(pq, index=False)
        files_fixed += 1
        total_fixed += n_bad

    print(f"Done in {time.time()-t0:.1f}s: fixed {total_fixed}/{total_scans} MS2 scans across {files_fixed} files.", flush=True)


if __name__ == "__main__":
    main()
