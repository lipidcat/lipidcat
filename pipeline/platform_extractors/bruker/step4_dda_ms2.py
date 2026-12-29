import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, sys, glob, json, time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from baf_reader import BafReader
from step3_targeted_ms2 import compute_ms1_context, build_consensus_spectrum

RAW_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Bruker_maXisII")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2")
os.makedirs(OUT_DIR, exist_ok=True)

def parse_dda_meta(bn):
    parts = bn.split("_")
    pol = parts[0]
    ce_mode = parts[3]
    ce = "CID20" if "CID20" in ce_mode else "CID40"
    filt = ce_mode.split("-")[1] if "-" in ce_mode else "Unknown"
    return pol, ce, filt

def process_dda_polarity(pol):
    d_files = sorted(glob.glob(os.path.join(RAW_DIR, f"{pol}_Eppendorf-E2027-BX_MS2_*.d")))
    print(f"\n=== Direct BAF DDA {pol}: {len(d_files)} .d files ===", flush=True)
    if not d_files:
        return pd.DataFrame()

    all_scans_by_ce = {"CID20": [], "CID40": []}
    for d_path in d_files:
        tf = time.time()
        bn = os.path.basename(d_path)
        _, ce, filt = parse_dda_meta(bn)
        with BafReader(d_path) as r:
            rows, steps = r.get_spectra_table()
            by_id = {row[0]: row for row in rows}
            parent_cache = {}
            ms2_rows = [row for row in rows if row[2] == 2 and 12.0 <= row[1] <= 1500.0]
            for sid, rt_s, ak, parent, lmz, lint, pmz_id, pint_id in ms2_rows:
                pmz = float(steps.get(sid, 0.0))
                if pmz <= 0:
                    continue
                mzs = r.read_double(lmz)
                ints = r.read_float(lint)
                tic = float(np.sum(ints)) if len(ints) else 0.0
                bp = float(np.max(ints)) if len(ints) else 0.0
                if parent in by_id:
                    if parent not in parent_cache:
                        pr = by_id[parent]
                        parent_cache[parent] = (r.read_double(pr[4]), r.read_float(pr[5]))
                    ms1_mzs, ms1_ints = parent_cache[parent]
                else:
                    ms1_mzs, ms1_ints = np.empty(0), np.empty(0)
                ms1_i, purity = compute_ms1_context(ms1_mzs, ms1_ints, pmz)
                all_scans_by_ce[ce].append({
                    "file": bn, "filt": filt, "rt": rt_s / 60.0, "pmz": pmz,
                    "ms1_int": ms1_i, "purity": purity, "tic": tic, "base_peak": bp,
                    "mzs": mzs, "ints": ints,
                })
        print(f"  [{time.time()-tf:4.1f}s] {bn[:54]}: MS2(0.2-25m)={len(ms2_rows)}, unique_parents={len(parent_cache)}", flush=True)

    records = []
    for ce, scans in all_scans_by_ce.items():
        if not scans:
            continue
        scans.sort(key=lambda x: (x["ms1_int"], x["base_peak"]), reverse=True)
        clusters = []
        for sc in scans:
            pmz, rt = sc["pmz"], sc["rt"]
            tol_mz = max(0.015, pmz * 15e-6)
            placed = False
            for c in clusters:
                if abs(pmz - c[0]) <= tol_mz and abs(rt - c[1]) <= 0.35:
                    c[2].append(sc)
                    placed = True
                    break
            if not placed:
                clusters.append([pmz, rt, [sc]])
        print(f"  [{pol} {ce}] {len(scans)} MS2 scans -> {len(clusters)} precursor clusters", flush=True)
        for ci, (cmz, crt, cscans) in enumerate(clusters):
            w = np.array([max(s["ms1_int"], 1.0) for s in cscans])
            med_pmz = float(np.average([s["pmz"] for s in cscans], weights=w))
            cons, meta, _ = build_consensus_spectrum(cscans, med_pmz)
            filts = sorted(set(s["filt"] for s in cscans))
            records.append({
                "dda_id": f"DDA_{pol}_{ce}_{ci+1:04d}",
                "pol": pol, "ce": ce,
                "filters_present": ",".join(filts), "n_filters": len(filts),
                "precursor_mz": round(med_pmz, 5),
                "rt_min": meta.get("apex_rt_min", round(crt, 3)),
                **meta,
                "consensus_ms2": json.dumps(cons),
            })

    df = pd.DataFrame(records)
    df.to_parquet(os.path.join(OUT_DIR, f"dda_{pol.lower()}_e2027_library.parquet"), index=False)
    df.to_csv(os.path.join(OUT_DIR, f"dda_{pol.lower()}_e2027_library.csv"), index=False)
    return df

def main():
    t0 = time.time()
    for pol in ["Pos", "Neg"]:
        df = process_dda_polarity(pol)
        if len(df) > 0:
            ok = df[df["status"] == "ok"]
            print(f"  Summary {pol}: total={len(df)}, ok={len(ok)}, chimeric={ok['chimeric_flag'].sum()}, low_frag={ok['low_frag_flag'].sum()}, median_purity={ok['precursor_purity'].median():.3f}", flush=True)
    print(f"\nDDA step done in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
