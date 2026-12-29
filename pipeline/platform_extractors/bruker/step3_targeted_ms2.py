import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, sys, glob, re, json, math, time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from baf_reader import BafReader

RAW_DIR  = str(_REPO_ROOT / "raw_data/Eppendorf/Bruker_maXisII")
MS1_TABLE = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet")
OUT_DIR  = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2")
os.makedirs(OUT_DIR, exist_ok=True)

def load_inclusion_list(d_path):
    rtmls = glob.glob(os.path.join(d_path, "*.m", "RetTimeMassListFile.Method"))
    targets = []
    if not rtmls:
        return targets
    txt = open(rtmls[0], encoding="utf-8", errors="replace").read()
    for m in re.finditer(r"<CRetTimeMass>(.*?)</CRetTimeMass>", txt, re.S):
        blk = m.group(1)
        mb = re.search(r"<MassBegin>([^<]+)</MassBegin>", blk)
        me = re.search(r"<MassEnd>([^<]+)</MassEnd>", blk)
        tm = re.search(r"<Time>([^<]+)</Time>", blk)
        tl = re.search(r"<Tolerance>([^<]+)</Tolerance>", blk)
        if mb and me:
            mz = 0.5 * (float(mb.group(1)) + float(me.group(1)))
            rt_m = float(tm.group(1)) / 60000.0 if tm else 0.0
            rt_tol = float(tl.group(1)) / 60000.0 if tl else 0.5
            targets.append((mz, rt_m, rt_tol))
    return targets

def compute_ms1_context(ms1_mzs, ms1_ints, prec_mz, iso_lo=0.5, iso_hi=0.5):
    if len(ms1_mzs) == 0:
        return 0.0, np.nan
    lo = np.searchsorted(ms1_mzs, prec_mz - iso_lo)
    hi = np.searchsorted(ms1_mzs, prec_mz + iso_hi)
    if lo >= hi:
        return 0.0, np.nan
    win_mzs = ms1_mzs[lo:hi]
    win_ints = ms1_ints[lo:hi]
    tot_int = float(np.sum(win_ints))
    if tot_int <= 0:
        return 0.0, np.nan
    tol = max(0.015, prec_mz * 20e-6)
    mask_p = np.abs(win_mzs - prec_mz) <= tol
    prec_int = float(np.max(win_ints[mask_p])) if np.any(mask_p) else 0.0
    iso_mask = mask_p | (np.abs(win_mzs - (prec_mz + 0.5017)) <= tol)
    purity = float(np.sum(win_ints[iso_mask]) / tot_int)
    return prec_int, purity

def build_consensus_spectrum(scans, prec_mz, merge_tol_da=0.015, merge_tol_ppm=20.0, min_rel_int=0.5, min_peak_sep_da=0.0205):
    if not scans:
        return [], {}, []
    max_ms1 = max(s["ms1_int"] for s in scans)
    max_tic = max(s["tic"] for s in scans)
    max_bp  = max(s["base_peak"] for s in scans)

    if max_ms1 >= 1000.0:
        sel = [s for s in scans if s["ms1_int"] >= 0.30 * max_ms1 and s["base_peak"] >= 120.0]
        if not sel:
            sel = [s for s in scans if s["ms1_int"] >= 0.15 * max_ms1 and s["base_peak"] >= 80.0]
    else:
        sel = []
    if not sel:
        sel = [s for s in scans if s["tic"] >= 0.30 * max_tic and s["base_peak"] >= 100.0]
    if not sel:
        sel = [max(scans, key=lambda x: x["base_peak"])]

    apex_scan = max(sel, key=lambda x: (x["ms1_int"], x["tic"]))
    am, ai = apex_scan["mzs"], apex_scan["ints"]
    amask = (am <= prec_mz + 2.0) & (ai > 0)
    am, ai = am[amask], ai[amask]
    if len(ai) > 0:
        abp = float(np.max(ai))
        apex_peaks = [(round(float(m), 5), round(float(i / abp * 100.0), 3))
                      for m, i in zip(am, ai) if (i / abp * 100.0) >= min_rel_int]
    else:
        apex_peaks = []

    all_pts = []
    for si, s in enumerate(sel):
        mzs, ints = s["mzs"], s["ints"]
        mask = (mzs <= prec_mz + 2.0) & (ints >= 30.0)
        for m, i in zip(mzs[mask], ints[mask]):
            all_pts.append((float(m), float(i), si))

    if not all_pts:
        return [], {"n_raw_scans": len(scans), "n_sel_scans": len(sel), "status": "empty"}, apex_peaks

    all_pts.sort(key=lambda x: x[1], reverse=True)
    clusters = []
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

    # Post-consensus >=20.5 mDa de-splitting (intensity-descending, preserving stronger peak exact m/z)
    kept.sort(key=lambda x: x[1], reverse=True)
    desplit = []
    for cmz, sum_w, nsc in kept:
        if any(abs(cmz - dmz) < min_peak_sep_da for dmz, _, _ in desplit):
            continue
        desplit.append((cmz, sum_w, nsc))

    desplit.sort(key=lambda x: x[0])
    max_k = max(k[1] for k in desplit)
    cons_peaks = [(round(k[0], 5), round(k[1] / max_k * 100.0, 3)) for k in desplit]

    # Isotope-aware precursor window [-0.5, +2.5] Da (captures M+1/M+2) & close 1-peak low_frag loophole
    in_prec_iso = lambda m: (-0.5 <= (m - prec_mz) <= 2.5)
    prec_frag_int = sum(p[1] for p in cons_peaks if in_prec_iso(p[0]))
    tot_frag_int = sum(p[1] for p in cons_peaks)
    prec_frac = prec_frag_int / tot_frag_int if tot_frag_int > 0 else 1.0
    n_non_prec_gt5 = sum(1 for p in cons_peaks if (not in_prec_iso(p[0])) and p[1] >= 5.0)

    purities = [s["purity"] for s in sel if not np.isnan(s["purity"])]
    med_purity = float(np.median(purities)) if purities else np.nan
    if len(ai) >= 10:
        noise_est = float(np.median(np.sort(ai)[:len(ai)//2]))
        snr = float(np.max(ai) / max(noise_est, 1.0))
    else:
        snr = float(max_bp / 50.0)

    meta = {
        "n_raw_scans": len(scans),
        "n_sel_scans": n_sel,
        "apex_rt_min": round(apex_scan["rt"], 3),
        "max_ms1_int": round(max_ms1, 1),
        "max_ms2_bp": round(max_bp, 1),
        "precursor_purity": round(med_purity, 3) if not np.isnan(med_purity) else np.nan,
        "ms2_snr": round(snr, 2),
        "n_fragments": len(cons_peaks),
        "n_non_prec_gt5pct": n_non_prec_gt5,
        "precursor_int_frac": round(prec_frac, 3),
        "low_frag_flag": bool((prec_frac > 0.85 and n_non_prec_gt5 <= 1) or len(cons_peaks) < 2),
        "chimeric_flag": bool(not np.isnan(med_purity) and med_purity < 0.70),
        "status": "ok" if (max_bp >= 150.0 and snr >= 3.0) else "low_signal",
    }
    return cons_peaks, meta, apex_peaks

def main():
    d_files = sorted(glob.glob(os.path.join(RAW_DIR, "Pos_Eppendorf-E27n30-BX_MS2_CID40_*.d")))
    print(f"Direct BAF processing of {len(d_files)} targeted CID40 .d files...", flush=True)
    ms1_df = pd.read_parquet(MS1_TABLE) if os.path.exists(MS1_TABLE) else None

    records = []
    t0 = time.time()
    for d_path in d_files:
        tf = time.time()
        bn = os.path.basename(d_path)
        inc_targets = load_inclusion_list(d_path)
        scan_buckets = {i: [] for i in range(len(inc_targets))}
        unmatched = []

        with BafReader(d_path) as r:
            rows, steps = r.get_spectra_table()
            by_id = {row[0]: row for row in rows}
            parent_cache = {}
            ms2_rows = [row for row in rows if row[2] == 2 and row[1] <= 1500.0]

            for sid, rt_s, ak, parent, lmz, lint, pmz_id, pint_id in ms2_rows:
                rt_m = rt_s / 60.0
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

                sc = {"rt": rt_m, "pmz": pmz, "ms1_int": ms1_i, "purity": purity,
                      "tic": tic, "base_peak": bp, "mzs": mzs, "ints": ints}
                best_ti, best_score = None, 1e9
                for ti, (tmz, trt, ttol) in enumerate(inc_targets):
                    if abs(pmz - tmz) <= 0.55 and abs(rt_m - trt) <= (ttol + 0.25):
                        score = abs(pmz - tmz) + 0.1 * abs(rt_m - trt)
                        if score < best_score:
                            best_score = score
                            best_ti = ti
                if best_ti is not None:
                    scan_buckets[best_ti].append(sc)
                else:
                    unmatched.append(sc)

        for ti, (tmz, trt, ttol) in enumerate(inc_targets):
            scans = scan_buckets[ti]
            if not scans:
                records.append({
                    "source_file": bn, "target_mz": round(tmz, 5), "sched_rt_min": round(trt, 3),
                    "obs_prec_mz": np.nan, "status": "no_ms2_scans", "n_raw_scans": 0,
                    "consensus_ms2": "[]", "apex_ms2": "[]",
                })
                continue
            obs_pmz = float(np.median([s["pmz"] for s in scans]))
            cons, meta, apex = build_consensus_spectrum(scans, obs_pmz)
            fid, ms1_mz, ms1_rt, fc_blk = None, np.nan, np.nan, np.nan
            if ms1_df is not None:
                d_ppm = np.abs(ms1_df["mz"].values - tmz) / tmz * 1e6
                d_rt = np.abs(ms1_df["rt_min"].values - meta.get("apex_rt_min", trt))
                cand = np.where((d_ppm <= 20.0) & (d_rt <= 0.5))[0]
                if len(cand) > 0:
                    best = cand[np.argmax(ms1_df["max_sample_mean"].values[cand])]
                    fid = ms1_df.iloc[best]["feature_id"]
                    ms1_mz = float(ms1_df.iloc[best]["mz"])
                    ms1_rt = float(ms1_df.iloc[best]["rt_min"])
                    fc_blk = float(ms1_df.iloc[best]["FC_E27n30_vs_Blk"])
            records.append({
                "source_file": bn, "target_mz": round(tmz, 5), "sched_rt_min": round(trt, 3),
                "obs_prec_mz": round(obs_pmz, 5), "ms1_feature_id": fid, "ms1_mz": ms1_mz,
                "ms1_rt_min": ms1_rt, "fc_vs_blk": fc_blk, "ce": "CID40(30-50eV)",
                **meta,
                "consensus_ms2": json.dumps(cons),
                "apex_ms2": json.dumps(apex),
            })
        print(f"  [{time.time()-tf:4.1f}s] {bn[:48]}: ms2={len(ms2_rows):3d}, tgts={len(inc_targets):2d}, hit={sum(1 for b in scan_buckets.values() if b):2d}, unm={len(unmatched)}", flush=True)

    out_df = pd.DataFrame(records)
    out_df.to_parquet(os.path.join(OUT_DIR, "targeted_cid40_library.parquet"), index=False)
    out_df.drop(columns=["apex_ms2"]).to_csv(os.path.join(OUT_DIR, "targeted_cid40_library.csv"), index=False)

    msp_path = os.path.join(OUT_DIR, "Bruker_Eppendorf_Pos_Targeted_CID40.msp")
    n_msp = 0
    with open(msp_path, "w", encoding="utf-8") as f:
        for idx, r in out_df.iterrows():
            peaks = json.loads(r["consensus_ms2"])
            if not peaks:
                continue
            n_msp += 1
            f.write(f"NAME: Bruker_Eppendorf_Tgt_{idx+1:03d}_mz{r['target_mz']:.4f}_RT{r.get('apex_rt_min', r['sched_rt_min']):.2f}\n")
            f.write(f"PRECURSORMZ: {r['ms1_mz'] if pd.notna(r.get('ms1_mz')) else r['obs_prec_mz']:.5f}\n")
            f.write(f"RETENTIONTIME: {r.get('apex_rt_min', r['sched_rt_min']):.3f}\n")
            f.write("IONMODE: Positive\n")
            f.write("INSTRUMENTTYPE: QTOF\n")
            f.write("INSTRUMENT: Bruker maXis II\n")
            f.write("COLLISIONENERGY: 40 (30-50 eV)\n")
            f.write(f"COMMENT: status={r['status']};purity={r.get('precursor_purity')};low_frag={r.get('low_frag_flag')};chimeric={r.get('chimeric_flag')};src={r['source_file']}\n")
            f.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                f.write(f"{m:.5f} {i:.3f}\n")
            f.write("\n")

    print(f"\nDone in {time.time()-t0:.1f}s! Total targets={len(out_df)}, MSP entries={n_msp}")
    print(out_df["status"].value_counts().to_string())
    ok = out_df[out_df["status"] == "ok"]
    print(f"OK spectra: {len(ok)} | chimeric (<0.70 purity): {ok['chimeric_flag'].sum()} | low_frag: {ok['low_frag_flag'].sum()} | median purity: {ok['precursor_purity'].median():.3f}")

if __name__ == "__main__":
    main()
