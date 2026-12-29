import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import json
import time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stageA_analyze import (
    stitch_windowed_ms1, align_feature_maps, measure_agc_gain,
    PAPER_MS1_CSV, BRUKER_MS1, RINGING_IDS
)
from ms2_consensus import build_qehf_consensus, write_msp

BASE_OUT = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf")
CACHE_MS1 = os.path.join(BASE_OUT, "cache", "ms1_features")
CACHE_MS2 = os.path.join(BASE_OUT, "cache", "ms2_scans")
META_CSV = os.path.join(BASE_OUT, "cache", "file_metadata.csv")
STAGEB_DIR = os.path.join(BASE_OUT, "stageB_full")
os.makedirs(STAGEB_DIR, exist_ok=True)

BATCHES = ["E27", "E29", "E30", "E30New"]

# Exact batch -> same-day blank acquisition date(s) mapping
BATCH_BLANK_DATES = {
    ("Pos", "E27"):    ["20260106"],
    ("Pos", "E29"):    ["20260106", "20260107"],
    ("Pos", "E30"):    ["20260107"],
    ("Pos", "E30New"): ["20260107", "20260108"],
    ("Neg", "E27"):    ["20260103"],
    ("Neg", "E29"):    ["20260103", "20260104"],
    ("Neg", "E30"):    ["20260104"],
    ("Neg", "E30New"): ["20260104", "20260105"],
}


def annotate_adducts_and_homologues(df, pol):
    if pol == "Pos":
        adduct_diffs = [
            ("+NH4 vs +H", 17.02655),
            ("+Na vs +H",  21.98194),
            ("+K vs +H",   37.95588),
            ("-H2O vs +H", -18.01056),
        ]
    else:
        adduct_diffs = [
            ("+FA-H vs -H",  46.00548),
            ("+Cl vs -H",    35.97668),
            ("-H2O vs -H",  -18.01056),
            ("+Na-2H vs -H", 21.98194),
        ]
    homologue_steps = [
        ("PEG(C2H4O)", 44.02621),
        ("PPG(C3H6O)", 58.04186),
        ("PDMS(C2H6OSi)", 74.01885),
    ]

    cand_mask = (df["n_batches_present"] >= 2) & (df["max_batch_stitched_mean"] >= 2e4)
    sub = df[cand_mask].copy().reset_index()
    adduct_notes = {i: [] for i in df.index}
    homol_notes = {i: [] for i in df.index}

    sub_mzs = sub["mz"].values
    sub_rts = sub["rt_min"].values
    sub_orig = sub["index"].values

    for a in range(len(sub)):
        co = np.where((np.abs(sub_rts - sub_rts[a]) <= 0.12) & (np.arange(len(sub)) != a))[0]
        for b in co:
            dm = sub_mzs[b] - sub_mzs[a]
            tol = max(0.006, sub_mzs[b] * 10e-6)
            for lbl, delta in adduct_diffs:
                if abs(dm - delta) <= tol:
                    adduct_notes[sub_orig[b]].append(f"{lbl} of {df.at[sub_orig[a], 'feature_id']}")
            if pol == "Pos":
                if abs(sub_mzs[b] - (2 * sub_mzs[a] - 1.00728)) <= max(0.008, sub_mzs[b] * 10e-6):
                    adduct_notes[sub_orig[b]].append(f"[2M+H]+ dimer of {df.at[sub_orig[a], 'feature_id']}")
                if abs(sub_mzs[b] - (2 * sub_mzs[a] + 20.97467)) <= max(0.008, sub_mzs[b] * 10e-6):
                    adduct_notes[sub_orig[b]].append(f"[2M+Na]+ dimer of {df.at[sub_orig[a], 'feature_id']}")
            else:
                if abs(sub_mzs[b] - (2 * sub_mzs[a] + 1.00728)) <= max(0.008, sub_mzs[b] * 10e-6):
                    adduct_notes[sub_orig[b]].append(f"[2M-H]- dimer of {df.at[sub_orig[a], 'feature_id']}")
        for hname, step in homologue_steps:
            hits_h = np.where((np.abs((sub_mzs - sub_mzs[a]) - step) <= 0.008) & (np.abs(sub_rts - sub_rts[a]) <= 2.5))[0]
            if len(hits_h) > 0:
                homol_notes[sub_orig[a]].append(hname)
                for b in hits_h:
                    homol_notes[sub_orig[b]].append(hname)

    df["adduct_dimer_rel"] = ["; ".join(sorted(set(adduct_notes[i]))[:3]) for i in df.index]
    df["homologue_series"] = ["; ".join(sorted(set(homol_notes[i]))) for i in df.index]
    return df


def build_full_ms2_library(meta_df, ms1_df, paper_pol_df, pol, ce_label):
    """Pool MS2 scans across all 4 batches for (pol, ce_label), cluster, build consensus, link to MS1 & Paper UBQ."""
    sub = meta_df[(~meta_df["is_blank"]) & (meta_df["pol"] == pol) & (meta_df["ce_label"] == ce_label)]
    all_scans = []
    for _, r in sub.iterrows():
        p = os.path.join(CACHE_MS2, f"{r['stem']}.parquet")
        if not os.path.exists(p):
            continue
        df = pd.read_parquet(p)
        if len(df) == 0:
            continue
        for _, s in df.iterrows():
            all_scans.append({
                "file": s["file"], "batch": r["batch"], "window": s["window"],
                "rt_min": float(s["rt_min"]), "prec_mz": float(s["prec_mz"]),
                "ms1_int": float(s["ms1_int"]),
                "purity": float(s["purity"]) if pd.notna(s["purity"]) else np.nan,
                "tic": float(s["tic"]), "base_peak": float(s["base_peak"]),
                "snr": float(s["snr"]), "noise_med": float(s["noise_med"]),
                "peaks": json.loads(s["peaks_json"]),
            })

    if not all_scans:
        return pd.DataFrame()

    # Seed clusters by highest MS1 intensity
    all_scans.sort(key=lambda x: (x["ms1_int"], x["base_peak"]), reverse=True)
    clusters = []
    for sc in all_scans:
        pmz, rt = sc["prec_mz"], sc["rt_min"]
        tol_mz = max(0.005, pmz * 10e-6)
        placed = False
        for c in clusters:
            if abs(pmz - c[0]) <= tol_mz and abs(rt - c[1]) <= 0.35:
                c[2].append(sc)
                placed = True
                break
        if not placed:
            clusters.append([pmz, rt, [sc]])

    m_mzs = ms1_df["mz"].values
    m_rts = ms1_df["rt_min"].values
    m_ints = ms1_df["max_batch_stitched_mean"].values

    p_mzs = paper_pol_df["m/z"].values
    p_rts = paper_pol_df["Average TR (min)"].values

    records = []
    for ci, (cmz, crt, cscans) in enumerate(clusters):
        w = np.array([max(s["ms1_int"], 1.0) for s in cscans])
        w_pmz = float(np.average([s["prec_mz"] for s in cscans], weights=w))
        cons, meta, _ = build_qehf_consensus(cscans, w_pmz)
        batches = sorted(set(s["batch"] for s in cscans))
        wins = sorted(set(s["window"] for s in cscans))
        rt_use = meta["apex_rt_min"] if pd.notna(meta["apex_rt_min"]) else round(crt, 3)

        # Link to aligned MS1 feature
        fid, batch_cls, n_b_ms1, blk_cov, max_fc = "", "", 0, "", np.nan
        cand = np.where((np.abs(m_mzs - w_pmz) / w_pmz * 1e6 <= 15.0) & (np.abs(m_rts - rt_use) <= 0.45))[0]
        if len(cand) > 0:
            best = cand[np.argmax(m_ints[cand])]
            mr = ms1_df.iloc[best]
            fid = mr["feature_id"]
            batch_cls = mr["batch_class"]
            n_b_ms1 = int(mr["n_batches_present"])
            blk_cov = mr["blank_coverage"]
            max_fc = mr["max_fc_vs_blk"]

        # Link to Paper UBQ
        ubq_id, ubq_name = "", ""
        pcand = np.where((np.abs(p_mzs - w_pmz) / w_pmz * 1e6 <= 20.0) & (np.abs(p_rts - rt_use) <= 0.8))[0]
        if len(pcand) > 0:
            pbest = pcand[np.argmin(np.abs(p_mzs[pcand] - w_pmz))]
            ubq_id = str(paper_pol_df.iloc[pbest]["Contaminant ID"])
            ubq_name = str(paper_pol_df.iloc[pbest]["Structural Identity (if available)"]).replace("\n", " ")

        records.append({
            "ms2_id": f"QEHF_{pol}_{ce_label}_{ci+1:05d}",
            "pol": pol,
            "ce_label": ce_label,
            "precursor_mz": round(w_pmz, 5),
            "rt_min": rt_use,
            "batches_ms2": ";".join(batches),
            "n_batches_ms2": len(batches),
            "windows": ";".join(wins),
            "ms1_feature_id": fid,
            "ms1_batch_class": batch_cls,
            "n_batches_ms1": n_b_ms1,
            "blank_coverage": blk_cov,
            "ms1_max_fc_vs_blk": round(float(max_fc), 2) if pd.notna(max_fc) else np.nan,
            "paper_ubq_id": ubq_id,
            "paper_ubq_name": ubq_name if ubq_name != "nan" else "",
            **meta,
            "consensus_ms2": json.dumps(cons),
        })

    return pd.DataFrame(records)


def main():
    t0 = time.time()
    meta_df = pd.read_csv(META_CSV)
    paper_ms1 = pd.read_csv(PAPER_MS1_CSV)
    is_pos = paper_ms1["Ion adduct"].astype(str).str.contains(r"\]\+|\]2\+", regex=True)
    paper_by_pol = {
        "Pos": paper_ms1[is_pos].copy().reset_index(drop=True),
        "Neg": paper_ms1[~is_pos].copy().reset_index(drop=True),
    }

    b_ms1 = pd.read_parquet(BRUKER_MS1)
    summary = {"stage": "Stage_B_Full_4Batches"}

    for pol in ["Pos", "Neg"]:
        print(f"\n==================== STAGE B: {pol} FULL 4-BATCH ALIGNMENT ====================", flush=True)
        pol_meta = meta_df[meta_df["pol"] == pol].copy()
        pol_meta["date_str"] = pol_meta["date"].astype(str)

        map_specs = []
        stitch_stats = {}
        agc_gains = []

        for batch in BATCHES:
            bsub = pol_meta[(~pol_meta["is_blank"]) & (pol_meta["batch"] == batch) & (~pol_meta["sub_tag"].fillna("").str.contains("Typo"))]
            s20_rows = bsub[bsub["ce_label"] == "sHCD20"]
            s40_rows = bsub[bsub["ce_label"] == "sHCD40"]
            sa_rows = bsub[bsub["ms_mode"] == "MS1"]

            st20, st20_stat = stitch_windowed_ms1(s20_rows, pol)
            st40, st40_stat = stitch_windowed_ms1(s40_rows, pol)
            stitch_stats[f"{batch}_sHCD20"] = st20_stat
            stitch_stats[f"{batch}_sHCD40"] = st40_stat
            print(f"  {batch:6s} stitched: sHCD20={st20_stat['n_stitched']} (bdup={st20_stat['n_boundary_jitter_dedup']}), sHCD40={st40_stat['n_stitched']} (bdup={st40_stat['n_boundary_jitter_dedup']})", flush=True)

            map_specs.append({"name": f"{batch}_sHCD20", "group": f"St_{batch}", "df": st20})
            map_specs.append({"name": f"{batch}_sHCD40", "group": f"St_{batch}", "df": st40})

            sa_dfs = []
            for _, r in sa_rows.iterrows():
                sdf = pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet"))
                sa_dfs.append(sdf)
                map_specs.append({"name": r["stem"], "group": f"SA_{batch}", "df": sdf})
            if sa_dfs and len(st20) > 0:
                g, _ = measure_agc_gain(st20, sa_dfs[0], pol)
                agc_gains.append(g)

        # Add same-day blanks ONLY for dates referenced by the 4 main batches (+ Neg 20260102 [150-750] ref)
        # (Excludes Pos 20260109 D07-B27Typo / Day-7 high-background blanks from inflating the 4-batch alignment)
        used_blk_dates = set()
        for b in BATCHES:
            used_blk_dates.update(BATCH_BLANK_DATES[(pol, b)])
        if pol == "Neg":
            used_blk_dates.add("20260102")
        blk_rows = pol_meta[(pol_meta["is_blank"]) & (pol_meta["ms_mode"] == "MS1") & (pol_meta["date_str"].isin(used_blk_dates))]
        blk_dates_present = sorted(blk_rows["date_str"].unique())
        for d in blk_dates_present:
            dsub = blk_rows[blk_rows["date_str"] == d]
            for _, r in dsub.iterrows():
                map_specs.append({"name": r["stem"], "group": f"Blk_{d}", "df": pd.read_parquet(os.path.join(CACHE_MS1, f"{r['stem']}.parquet"))})

        med_agc = float(np.median(agc_gains)) if agc_gains else 1.0
        print(f"  Aligning {len(map_specs)} maps ({pol}, median AGC gain={med_agc:.3f}x)...", flush=True)
        adf = align_feature_maps(map_specs, mz_tol_ppm=10.0, rt_tol_s=25.0)
        adf["feature_id"] = [f"QEHF_{pol[0]}{i+1:05d}" for i in range(len(adf))]

        blk_floor = 20000.0 if pol == "Pos" else 10000.0
        adf["blank_coverage"] = np.where(
            (adf["mz"] >= 250.0) & (adf["mz"] <= 1000.0), "same_day_blank_250_1000",
            np.where((pol == "Neg") & (adf["mz"] >= 150.0) & (adf["mz"] < 250.0), "d02_blank_150_250_ref", "out_of_blank_mz_range")
        )

        # Compute per-batch same-day blank mean & FC
        for batch in BATCHES:
            bdates = BATCH_BLANK_DATES[(pol, batch)]
            bcols = [f"Blk_{d}_mean" for d in bdates if f"Blk_{d}_mean" in adf.columns]
            if bcols:
                blk_same_mean = adf[bcols].mean(axis=1)
            else:
                blk_same_mean = pd.Series(0.0, index=adf.index)
            adf[f"BlkSameDay_{batch}_mean"] = blk_same_mean
            in_rng = (adf["blank_coverage"] == "same_day_blank_250_1000")
            adf[f"FC_{batch}_sa_vs_blk"] = np.where(in_rng, adf[f"SA_{batch}_mean"] / np.maximum(blk_same_mean, blk_floor), np.nan)
            adf[f"FC_{batch}_st_adj_vs_blk"] = np.where(in_rng, (adf[f"St_{batch}_mean"] / max(med_agc, 1.0)) / np.maximum(blk_same_mean, blk_floor), np.nan)
            adf[f"FC_{batch}_best"] = np.nanmax(
                np.vstack([adf[f"FC_{batch}_sa_vs_blk"].values, adf[f"FC_{batch}_st_adj_vs_blk"].values]), axis=0
            )
            if pol == "Neg" and "Blk_20260102_mean" in adf.columns:
                d02_rng = (adf["blank_coverage"] == "d02_blank_150_250_ref")
                fc_d02 = (adf[f"St_{batch}_mean"] / max(med_agc, 1.0)) / np.maximum(adf["Blk_20260102_mean"], blk_floor)
                adf[f"FC_{batch}_best"] = np.where(d02_rng, fc_d02, adf[f"FC_{batch}_best"])

        # Presence & ubiquity classification across the 4 batches
        present_mat = np.column_stack([(adf[f"St_{b}_n"].values >= 1) | (adf[f"SA_{b}_n"].values >= 1) for b in BATCHES])
        rep2_mat = np.column_stack([(adf[f"St_{b}_n"].values == 2) for b in BATCHES])
        fc2_mat = np.column_stack([(adf[f"FC_{b}_best"].values >= 2.0) for b in BATCHES])

        adf["n_batches_present"] = present_mat.sum(axis=1)
        adf["n_batches_2of2_stitched"] = rep2_mat.sum(axis=1)
        adf["n_batches_fc2"] = fc2_mat.sum(axis=1)
        adf["batches_present"] = [
            ";".join(BATCHES[j] for j in range(4) if present_mat[i, j]) for i in range(len(adf))
        ]
        adf["max_batch_stitched_mean"] = adf[[f"St_{b}_mean" for b in BATCHES]].max(axis=1)
        adf["max_fc_vs_blk"] = np.nanmax(adf[[f"FC_{b}_best" for b in BATCHES]].values, axis=1)

        # Classify every feature cleanly (honor BOTH same_day_blank_250_1000 and Neg d02_blank_150_250_ref!)
        bclasses = []
        for i in range(len(adf)):
            nb = adf.at[i, "n_batches_present"]
            nfc = adf.at[i, "n_batches_fc2"]
            cov = adf.at[i, "blank_coverage"]
            has_blk = cov in ("same_day_blank_250_1000", "d02_blank_150_250_ref")
            if nb == 0:
                bclasses.append("blank_only")
            elif has_blk and nfc == 0:
                bclasses.append("solvent_background_fc_lt2")
            elif nb == 4:
                if has_blk and nfc < 3:
                    bclasses.append("ubiquitous_4of4_weak_blk_fc")
                else:
                    bclasses.append("ubiquitous_4of4")
            elif nb == 3:
                if adf.at[i, "batches_present"] == "E27;E29;E30":
                    bclasses.append("bx3x_3of3_not_E30New1x")
                else:
                    bclasses.append("near_ubiquitous_3of4")
            else:
                bclasses.append("batch_specific_1_2of4")
        adf["batch_class"] = bclasses

        # Annotate adducts/dimers/homologues
        adf = annotate_adducts_and_homologues(adf, pol)

        # Cross-link Paper UBQ targets
        pref = paper_by_pol[pol]
        pmz_arr, prt_arr = pref["m/z"].values, pref["Average TR (min)"].values
        ubq_ids, ubq_names = [], []
        for mz_v, rt_v in zip(adf["mz"].values, adf["rt_min"].values):
            hit = np.where((np.abs(pmz_arr - mz_v) / mz_v * 1e6 <= 20.0) & (np.abs(prt_arr - rt_v) <= 0.8))[0]
            if len(hit) > 0:
                b = hit[np.argmin(np.abs(pmz_arr[hit] - mz_v))]
                ubq_ids.append(str(pref.iloc[b]["Contaminant ID"]))
                nm = str(pref.iloc[b]["Structural Identity (if available)"]).replace("\n", " ")
                ubq_names.append("" if nm == "nan" else nm)
            else:
                ubq_ids.append("")
                ubq_names.append("")
        adf["paper_ubq_id"] = ubq_ids
        adf["paper_ubq_name"] = ubq_names

        # Build Stage B MS2 libraries (sHCD20 & sHCD40) and link MS2 tiers back onto MS1 table
        tier_rank = {"A_High": 5, "B1_Chimeric": 4, "B2_LowFrag": 3, "C_LowSignal": 2, "D_NoMS2": 1}
        ms2_stats = {}
        for ce in ["sHCD20", "sHCD40"]:
            lib = build_full_ms2_library(meta_df, adf, pref, pol, ce)
            p_base = os.path.join(STAGEB_DIR, f"qehf_{pol.lower()}_{ce.lower()}_library")
            lib.to_parquet(p_base + ".parquet", index=False)
            lib.to_csv(p_base + ".csv", index=False)
            n_msp = write_msp(lib, p_base + ".msp", polarity="Positive" if pol == "Pos" else "Negative", ce_desc=ce)
            tcounts = lib["quality_tier"].value_counts().to_dict() if len(lib) else {}
            print(f"  MS2 {pol} {ce}: {len(lib)} consensus spectra (MSP={n_msp}) | tiers={tcounts}", flush=True)
            ms2_stats[ce] = {"n_spectra": len(lib), "n_msp": n_msp, "tiers": tcounts}

            # Map best MS2 tier + ms2_id back to aligned MS1 table
            fid_to_best = {}
            for _, lr in lib.iterrows():
                fid = lr["ms1_feature_id"]
                if not fid:
                    continue
                tr = tier_rank.get(lr["quality_tier"], 0)
                cur = fid_to_best.get(fid)
                if cur is None or (tr, lr["max_ms2_bp"]) > (cur[0], cur[1]):
                    fid_to_best[fid] = (tr, lr["max_ms2_bp"], lr["quality_tier"], lr["ms2_id"])

            adf[f"ms2_tier_{ce.lower()}"] = [fid_to_best[fid][2] if fid in fid_to_best else "D_NoMS2" for fid in adf["feature_id"]]
            adf[f"ms2_id_{ce.lower()}"] = [fid_to_best[fid][3] if fid in fid_to_best else "" for fid in adf["feature_id"]]

        # Save aligned MS1 table
        ms1_base = os.path.join(STAGEB_DIR, f"qehf_{pol.lower()}_aligned_ms1")
        adf.to_parquet(ms1_base + ".parquet", index=False)
        adf.to_csv(ms1_base + ".csv", index=False)

        # Print summary stats
        bcls_counts = adf["batch_class"].value_counts().to_dict()
        ubq4 = adf[adf["batch_class"] == "ubiquitous_4of4"]
        ubq_paper_hit = set(adf[adf["paper_ubq_id"] != ""]["paper_ubq_id"])
        # Exact Paper UBQ row-level recall across all 4 batches
        samp = adf[adf["n_batches_present"] >= 1]
        smz, srt = samp["mz"].values, samp["rt_min"].values
        row_hits = 0
        row_hits_ng = 0
        non_ghost_total = 0
        for _, pr in pref.iterrows():
            is_g = pr["Contaminant ID"] in RINGING_IDS
            if not is_g:
                non_ghost_total += 1
            hit = np.any((np.abs(smz - float(pr["m/z"])) / float(pr["m/z"]) * 1e6 <= 20.0) & (np.abs(srt - float(pr["Average TR (min)"])) <= 0.8))
            if hit:
                row_hits += 1
                if not is_g:
                    row_hits_ng += 1

        print(f"  Aligned {pol} MS1 total={len(adf)} | batch_class={bcls_counts}", flush=True)
        print(f"    Ubiquitous 4/4 MS2 tiers (sHCD20): {ubq4['ms2_tier_shcd20'].value_counts().to_dict()}", flush=True)
        print(f"    Ubiquitous 4/4 MS2 tiers (sHCD40): {ubq4['ms2_tier_shcd40'].value_counts().to_dict()}", flush=True)
        print(f"    Paper {pol} UBQ 4-batch recall: {row_hits}/{len(pref)} (non-ghost: {row_hits_ng}/{non_ghost_total})", flush=True)

        summary[pol.lower()] = {
            "n_maps_aligned": len(map_specs),
            "median_agc_gain": round(med_agc, 3),
            "stitch_stats": stitch_stats,
            "aligned_ms1_total": len(adf),
            "batch_class_counts": bcls_counts,
            "ubiquitous_4of4_ms2_tiers_shcd20": ubq4["ms2_tier_shcd20"].value_counts().to_dict(),
            "ubiquitous_4of4_ms2_tiers_shcd40": ubq4["ms2_tier_shcd40"].value_counts().to_dict(),
            "paper_ubq_recall_all": f"{row_hits}/{len(pref)}",
            "paper_ubq_recall_non_ghost": f"{row_hits_ng}/{non_ghost_total}",
            "ms2_libraries": ms2_stats,
        }

    with open(os.path.join(STAGEB_DIR, "stageB_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)

    print(f"\nStage B full build finished in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
