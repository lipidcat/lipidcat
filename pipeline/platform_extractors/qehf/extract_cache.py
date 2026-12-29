import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import glob
import time
import argparse
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from thermo_qehf_raw_io import extract_raw_ms1_and_ms2, parse_qehf_filename

RAW_EPP_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Thermo_QExactive_HF")
RAW_BLK_DIR = str(_REPO_ROOT / "raw_data/Blanks/Thermo_QExactive_HF")
BASE_OUT = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf")
CACHE_MS1 = os.path.join(BASE_OUT, "cache", "ms1_features")
CACHE_MS2 = os.path.join(BASE_OUT, "cache", "ms2_scans")
META_CSV = os.path.join(BASE_OUT, "cache", "file_metadata.csv")

os.makedirs(CACHE_MS1, exist_ok=True)
os.makedirs(CACHE_MS2, exist_ok=True)


def select_files(mode):
    epp_files = sorted(glob.glob(os.path.join(RAW_EPP_DIR, "*.raw")))
    blk_files = sorted(glob.glob(os.path.join(RAW_BLK_DIR, "*.raw")))

    epp_info = [parse_qehf_filename(f) for f in epp_files]
    blk_info = [parse_qehf_filename(f) for f in blk_files]

    if mode == "stageA":
        # E27 Pos (20260106) + E27 Neg (20260103) + same-day blanks (+ D02-Blk01 [150-750] Neg ref)
        sel_epp = [x for x in epp_info if x["batch"] == "E27" and "Typo" not in x["sub_tag"]]
        sel_blk = [
            x for x in blk_info
            if (x["pol"] == "Pos" and x["date"] == "20260106" and x["ms_mode"] == "MS1")
            or (x["pol"] == "Neg" and x["date"] in ("20260102", "20260103") and x["ms_mode"] == "MS1")
        ]
        return sel_epp + sel_blk

    elif mode == "stageB":
        # All 181 Eppendorf raw files + same-day blanks (up to 5 per pol+date for dates with many blanks)
        # Keep all blanks for sample dates with <= 5 blanks, and 5 evenly spaced blanks for dates with > 5 blanks
        sample_dates = set((x["pol"], x["date"]) for x in epp_info)
        sample_dates.add(("Neg", "20260102"))  # [150-750] reference blank
        by_pd = {}
        for x in blk_info:
            if x["ms_mode"] != "MS1":
                continue
            k = (x["pol"], x["date"])
            if k in sample_dates:
                by_pd.setdefault(k, []).append(x)
        sel_blk = []
        for k, lst in sorted(by_pd.items()):
            if len(lst) <= 5:
                sel_blk.extend(lst)
            else:
                # pick 5 evenly spaced across the day
                idxs = sorted(set(int(round(i * (len(lst) - 1) / 4)) for i in range(5)))
                sel_blk.extend([lst[i] for i in idxs])
        return epp_info + sel_blk
    else:
        raise ValueError(f"Unknown mode: {mode}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["stageA", "stageB"], default="stageA")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    targets = select_files(args.mode)
    print(f"[{args.mode}] Selected {len(targets)} raw files to extract/cache.", flush=True)

    meta_map = {}
    if os.path.exists(META_CSV):
        old = pd.read_csv(META_CSV)
        for _, r in old.iterrows():
            meta_map[r["stem"]] = r.to_dict()

    t_all = time.time()
    n_done = 0
    n_skip = 0

    for idx, info in enumerate(targets, 1):
        stem = info["stem"]
        p_ms1 = os.path.join(CACHE_MS1, f"{stem}.parquet")
        p_ms2 = os.path.join(CACHE_MS2, f"{stem}.parquet")

        need_ms2 = (info["ms_mode"] == "MS2")
        already = (
            (not args.force)
            and os.path.exists(p_ms1)
            and (not need_ms2 or os.path.exists(p_ms2))
            and (stem in meta_map)
        )
        if already:
            n_skip += 1
            continue

        ms1_df, ms2_df, meta = extract_raw_ms1_and_ms2(
            info["path"],
            rt_min_lo=0.2,
            rt_min_hi=25.0,
            extract_ms1_features=True,
            extract_ms2_scans=need_ms2,
            min_snr_ms1=2.0,
            prewarm=True,
        )
        ms1_df.to_parquet(p_ms1, index=False)
        if need_ms2:
            ms2_df.to_parquet(p_ms2, index=False)
        meta_map[stem] = meta
        n_done += 1

        if n_done % 10 == 0 or idx == len(targets):
            pd.DataFrame(list(meta_map.values())).sort_values(["is_blank", "pol", "batch", "ms_mode", "ce_label", "window", "file"]).to_csv(META_CSV, index=False)

        print(
            f"  [{idx:3d}/{len(targets)}] {info['file'][:62]:62s} | "
            f"pre={meta['prewarm_sec']:4.1f}s rd={meta['read_sec']:4.1f}s ff={meta['ff_sec']:4.1f}s | "
            f"MS1={meta['n_ms1_features']:5d} MS2={meta['ms2_in_rt']:4d} [{meta['ms1_low_mass']:.0f}-{meta['ms1_high_mass']:.0f}]",
            flush=True,
        )

    pd.DataFrame(list(meta_map.values())).sort_values(["is_blank", "pol", "batch", "ms_mode", "ce_label", "window", "file"]).to_csv(META_CSV, index=False)
    print(f"\n[{args.mode}] Finished in {time.time()-t_all:.1f}s (extracted={n_done}, skipped_cached={n_skip}, total_meta={len(meta_map)}).", flush=True)


if __name__ == "__main__":
    main()
