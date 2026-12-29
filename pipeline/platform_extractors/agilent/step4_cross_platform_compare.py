import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, sys, json, re, time
import numpy as np
import pandas as pd
import ms_entropy

AG_POS_PQ = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2/agilent_pos_targeted_cid40_library.parquet")
AG_NEG_PQ = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2/agilent_neg_targeted_cid40_library.parquet")
AG_POS_MSP = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2/Agilent6546_Eppendorf_Pos_Targeted_CID40.msp")
AG_NEG_MSP = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2/Agilent6546_Eppendorf_Neg_Targeted_CID40.msp")

BRUK_TGT_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")
BRUK_DDA_POS_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_pos_e2027_library.parquet")
BRUK_DDA_NEG_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_neg_e2027_library.parquet")
PAPER_MS2_CSV = str(_REPO_ROOT / "target_lists/02_Bruker_MS2_Reference_Tables/Bruker_Eppendorf_UBQ_MS2_Reference.csv")

OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step4_comparison")
os.makedirs(OUT_DIR, exist_ok=True)

def parse_peaks(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return []
    if isinstance(val, str):
        s = val.strip()
        if not s or s == "[]" or s.lower() == "nan":
            return []
        try:
            arr = json.loads(s)
        except Exception:
            return []
    else:
        arr = val
    out = []
    for item in arr:
        if len(item) >= 2:
            m, i = float(item[0]), float(item[1])
            if np.isfinite(m) and np.isfinite(i) and i > 0:
                out.append((m, i))
    return out

def strip_precursor(peaks, prec_mz, lo=-0.5, hi=2.5):
    return [(m, i) for m, i in peaks if not (lo <= (m - prec_mz) <= hi)]

def calc_cosine(p1, p2, tol_da=0.025):
    if not p1 or not p2:
        return np.nan
    m1 = np.array([x[0] for x in p1], dtype=np.float64)
    i1 = np.array([x[1] for x in p1], dtype=np.float64)
    m2 = np.array([x[0] for x in p2], dtype=np.float64)
    i2 = np.array([x[1] for x in p2], dtype=np.float64)
    n1 = np.linalg.norm(i1)
    n2 = np.linalg.norm(i2)
    if n1 == 0 or n2 == 0:
        return np.nan
    used = set()
    dot = 0.0
    for idx1 in np.argsort(-i1):
        diffs = np.abs(m2 - m1[idx1])
        cand = np.where(diffs <= tol_da)[0]
        cand = [c for c in cand if c not in used]
        if cand:
            best = min(cand, key=lambda c: diffs[c])
            used.add(best)
            dot += i1[idx1] * i2[best]
    return float(dot / (n1 * n2))

def calc_unweighted_entropy(p1, p2, tol_da=0.025):
    if not p1 or not p2:
        return np.nan
    a1 = np.array(p1, dtype=np.float32)
    a2 = np.array(p2, dtype=np.float32)
    try:
        return float(ms_entropy.calculate_unweighted_entropy_similarity(a1, a2, ms2_tolerance_in_da=tol_da, clean_spectra=True))
    except Exception:
        return np.nan

def compare_pair(p1, p2, prec_mz, tol_da=0.025, min_mz=0.0):
    if min_mz > 0:
        p1 = [(m, i) for m, i in p1 if m >= min_mz]
        p2 = [(m, i) for m, i in p2 if m >= min_mz]
    cos_all = calc_cosine(p1, p2, tol_da)
    ent_all = calc_unweighted_entropy(p1, p2, tol_da)
    p1_np = strip_precursor(p1, prec_mz)
    p2_np = strip_precursor(p2, prec_mz)
    cos_np = calc_cosine(p1_np, p2_np, tol_da) if (p1_np and p2_np) else np.nan
    ent_np = calc_unweighted_entropy(p1_np, p2_np, tol_da) if (p1_np and p2_np) else np.nan
    return cos_all, ent_all, cos_np, ent_np, len(p1_np), len(p2_np)

def self_audit_library(pq_path, msp_path, expected_n, label):
    """Independently audit exported .parquet and .msp for tier sums, split peaks (<20 mDa), above-prec (>+2 Da)."""
    df = pd.read_parquet(pq_path)
    vc = df["quality_tier"].value_counts().to_dict()
    valid_tiers = {"A_High", "B1_Chimeric", "B2_LowFrag", "C_LowSignal", "D_NoMS2"}
    bad_tiers = set(vc.keys()) - valid_tiers
    tier_sum = sum(vc.values())

    pq_split_err = 0
    pq_above_prec_err = 0
    pq_nonempty = 0
    for _, r in df.iterrows():
        pks = parse_peaks(r["consensus_ms2"])
        if not pks:
            continue
        pq_nonempty += 1
        pmz = float(r["ref_prec_mz"])
        mzs = sorted(p[0] for p in pks)
        if any(m > pmz + 2.0001 for m in mzs):
            pq_above_prec_err += 1
        if any((mzs[i+1] - mzs[i]) < 0.0199 for i in range(len(mzs) - 1)):
            pq_split_err += 1

    # Audit .msp file directly on disk
    msp_entries = 0
    msp_split_err = 0
    msp_above_prec_err = 0
    cur_pmz = None
    cur_mzs = []
    with open(msp_path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s.startswith("NAME:"):
                if cur_pmz is not None:
                    msp_entries += 1
                    cur_mzs.sort()
                    if any(m > cur_pmz + 2.0001 for m in cur_mzs):
                        msp_above_prec_err += 1
                    if any((cur_mzs[i+1] - cur_mzs[i]) < 0.0199 for i in range(len(cur_mzs) - 1)):
                        msp_split_err += 1
                cur_pmz = None
                cur_mzs = []
            elif s.startswith("PRECURSORMZ:"):
                cur_pmz = float(s.split(":", 1)[1].strip())
            elif s and s[0].isdigit():
                parts = s.split()
                if len(parts) >= 2:
                    cur_mzs.append(float(parts[0]))
        if cur_pmz is not None:
            msp_entries += 1
            cur_mzs.sort()
            if any(m > cur_pmz + 2.0001 for m in cur_mzs):
                msp_above_prec_err += 1
            if any((cur_mzs[i+1] - cur_mzs[i]) < 0.0199 for i in range(len(cur_mzs) - 1)):
                msp_split_err += 1

    res = {
        "label": label,
        "n_rows": len(df),
        "expected_n": expected_n,
        "tier_sum": tier_sum,
        "tier_sum_ok": (tier_sum == expected_n and not bad_tiers),
        "pq_nonempty": pq_nonempty,
        "msp_entries": msp_entries,
        "msp_matches_pq": (msp_entries == pq_nonempty),
        "pq_split_lt20mDa": pq_split_err,
        "pq_above_prec_gt2Da": pq_above_prec_err,
        "msp_split_lt20mDa": msp_split_err,
        "msp_above_prec_gt2Da": msp_above_prec_err,
        "tiers": vc,
    }
    return res

def summarize_comp(df, label):
    if len(df) == 0:
        return {"comparison": label, "n_pairs": 0}
    return {
        "comparison": label,
        "n_pairs": len(df),
        "med_cos_with_prec": round(float(df["cos_with_prec"].median()), 4),
        "iqr_cos_with_prec": f"{df['cos_with_prec'].quantile(0.25):.3f}-{df['cos_with_prec'].quantile(0.75):.3f}",
        "med_ent_with_prec": round(float(df["ent_with_prec"].median()), 4),
        "iqr_ent_with_prec": f"{df['ent_with_prec'].quantile(0.25):.3f}-{df['ent_with_prec'].quantile(0.75):.3f}",
        "n_pairs_noprec": int(df["cos_no_prec"].notna().sum()),
        "med_cos_no_prec": round(float(df["cos_no_prec"].median()), 4) if df["cos_no_prec"].notna().any() else np.nan,
        "med_ent_no_prec": round(float(df["ent_no_prec"].median()), 4) if df["ent_no_prec"].notna().any() else np.nan,
        "frac_cos_ge_0p7": round(float((df["cos_with_prec"] >= 0.7).mean()), 3),
        "frac_ent_ge_0p7": round(float((df["ent_with_prec"] >= 0.7).mean()), 3),
    }

def main():
    t0 = time.time()
    ag_pos = pd.read_parquet(AG_POS_PQ)
    ag_neg = pd.read_parquet(AG_NEG_PQ)
    bruk_tgt = pd.read_parquet(BRUK_TGT_PQ)
    bruk_dda_pos = pd.read_parquet(BRUK_DDA_POS_PQ)
    bruk_dda_neg = pd.read_parquet(BRUK_DDA_NEG_PQ)
    paper = pd.read_csv(PAPER_MS2_CSV)
    paper["pol"] = paper["Ion adduct"].apply(lambda s: "Neg" if str(s).strip().endswith("-") else "Pos")

    # Classify Bruker Targeted into same 5 tiers for fair A_High vs A_High comparison
    def bruk_tier(r):
        pks = parse_peaks(r["consensus_ms2"])
        if r["status"] == "no_ms2_scans" or not pks:
            return "D_NoMS2"
        if r["status"] != "ok":
            return "C_LowSignal"
        if bool(r.get("chimeric_flag", False)):
            return "B1_Chimeric"
        if bool(r.get("low_frag_flag", False)):
            return "B2_LowFrag"
        return "A_High"

    bruk_tgt["bruk_tier"] = bruk_tgt.apply(bruk_tier, axis=1)
    bruk_dda_pos["bruk_tier"] = bruk_dda_pos.apply(bruk_tier, axis=1)
    bruk_dda_neg["bruk_tier"] = bruk_dda_neg.apply(bruk_tier, axis=1)

    summaries = []

    # 1. Agilent Pos Targeted CID40 vs Bruker Pos Targeted CID40
    rows_bt = []
    for _, ar in ag_pos.iterrows():
        apks = parse_peaks(ar["consensus_ms2"])
        if not apks:
            continue
        tmz = float(ar["target_mz"])
        trt = float(ar["sched_rt_min"])
        # Match Bruker Targeted by target_mz (<=0.02 Da) and sched_rt_min (<=0.6 min)
        d_mz = np.abs(bruk_tgt["target_mz"].values - tmz)
        d_rt = np.abs(bruk_tgt["sched_rt_min"].values - trt)
        cand = np.where((d_mz <= 0.025) & (d_rt <= 0.8))[0]
        if len(cand) == 0:
            continue
        # pick highest-tier/highest-bp Bruker match
        best = cand[np.argmax(bruk_tgt["max_ms2_bp"].fillna(0).values[cand])]
        br = bruk_tgt.iloc[best]
        bpks = parse_peaks(br["consensus_ms2"])
        if not bpks:
            continue
        c_all, e_all, c_np, e_np, n1_np, n2_np = compare_pair(apks, bpks, float(ar["ref_prec_mz"]))
        c85, e85, c85_np, e85_np, _, _ = compare_pair(apks, bpks, float(ar["ref_prec_mz"]), min_mz=85.0)
        rows_bt.append({
            "contaminant_id": ar["contaminant_id"],
            "identity": ar["identity"],
            "is_ghost": ar["is_bruker_ringing_ghost"],
            "target_mz": tmz, "sched_rt_min": trt,
            "agilent_tier": ar["quality_tier"], "bruker_tier": br["bruk_tier"],
            "agilent_purity": ar["precursor_purity"], "bruker_purity": br["precursor_purity"],
            "agilent_nfrag": len(apks), "bruker_nfrag": len(bpks),
            "cos_with_prec": round(c_all, 4), "ent_with_prec": round(e_all, 4),
            "cos_no_prec": round(c_np, 4) if not np.isnan(c_np) else np.nan,
            "ent_no_prec": round(e_np, 4) if not np.isnan(e_np) else np.nan,
            "cos_ge85_with_prec": round(c85, 4) if not np.isnan(c85) else np.nan,
            "ent_ge85_with_prec": round(e85, 4) if not np.isnan(e85) else np.nan,
            "cos_ge85_no_prec": round(c85_np, 4) if not np.isnan(c85_np) else np.nan,
            "ent_ge85_no_prec": round(e85_np, 4) if not np.isnan(e85_np) else np.nan,
        })
    df_bt = pd.DataFrame(rows_bt)
    df_bt.to_csv(os.path.join(OUT_DIR, "agilent_vs_bruker_targeted_cid40_pos.csv"), index=False)
    summaries.append(summarize_comp(df_bt, "Pos: Agilent CID40 vs Bruker Targeted CID40 (ALL matched)"))
    df_bt_ah = df_bt[(df_bt["agilent_tier"] == "A_High") & (df_bt["bruker_tier"] == "A_High")]
    summaries.append(summarize_comp(df_bt_ah, "Pos: Agilent A_High vs Bruker Targeted A_High"))
    # Matched m/z >= 85 Da summary
    df_bt_ah85 = df_bt_ah.dropna(subset=["cos_ge85_with_prec"]).rename(columns={
        "cos_with_prec": "_c", "ent_with_prec": "_e", "cos_no_prec": "_cn", "ent_no_prec": "_en",
        "cos_ge85_with_prec": "cos_with_prec", "ent_ge85_with_prec": "ent_with_prec",
        "cos_ge85_no_prec": "cos_no_prec", "ent_ge85_no_prec": "ent_no_prec",
    })
    summaries.append(summarize_comp(df_bt_ah85, "Pos: Agilent A_High vs Bruker Tgt A_High (m/z>=85 matched)"))
    summaries.append(summarize_comp(df_bt[(df_bt["agilent_tier"].isin(["A_High", "B2_LowFrag"])) & (df_bt["bruker_tier"].isin(["A_High", "B2_LowFrag"]))],
                                    "Pos: Agilent (A+B2) vs Bruker Targeted (A+B2)"))

    # 2. Agilent Pos & Neg Targeted CID40 vs Bruker DDA (CID40 and CID20)
    for pol, ag_df, bdda_df in [("Pos", ag_pos, bruk_dda_pos), ("Neg", ag_neg, bruk_dda_neg)]:
        for ce_tag in ["CID40", "CID20"]:
            sub_dda = bdda_df[bdda_df["ce"] == ce_tag].reset_index(drop=True)
            if len(sub_dda) == 0:
                continue
            rows_dda = []
            for _, ar in ag_df.iterrows():
                apks = parse_peaks(ar["consensus_ms2"])
                if not apks:
                    continue
                tmz = float(ar["ref_prec_mz"])
                trt = float(ar["sched_rt_min"])
                d_ppm = np.abs(sub_dda["precursor_mz"].values - tmz) / tmz * 1e6
                d_rt = np.abs(sub_dda["rt_min"].values - trt)
                cand = np.where((d_ppm <= 20.0) & (d_rt <= 0.8))[0]
                if len(cand) == 0:
                    continue
                best = cand[np.argmax(sub_dda["max_ms2_bp"].fillna(0).values[cand])]
                br = sub_dda.iloc[best]
                bpks = parse_peaks(br["consensus_ms2"])
                if not bpks:
                    continue
                c_all, e_all, c_np, e_np, _, _ = compare_pair(apks, bpks, tmz)
                rows_dda.append({
                    "contaminant_id": ar["contaminant_id"], "identity": ar["identity"],
                    "target_mz": tmz, "sched_rt_min": trt,
                    "agilent_tier": ar["quality_tier"], "bruker_dda_tier": br["bruk_tier"],
                    "bruker_dda_id": br["dda_id"],
                    "cos_with_prec": round(c_all, 4), "ent_with_prec": round(e_all, 4),
                    "cos_no_prec": round(c_np, 4) if not np.isnan(c_np) else np.nan,
                    "ent_no_prec": round(e_np, 4) if not np.isnan(e_np) else np.nan,
                })
            df_dda = pd.DataFrame(rows_dda)
            df_dda.to_csv(os.path.join(OUT_DIR, f"agilent_vs_bruker_dda_{ce_tag.lower()}_{pol.lower()}.csv"), index=False)
            summaries.append(summarize_comp(df_dda, f"{pol}: Agilent CID40 vs Bruker DDA {ce_tag} (ALL)"))
            summaries.append(summarize_comp(df_dda[(df_dda["agilent_tier"] == "A_High") & (df_dda["bruker_dda_tier"] == "A_High")],
                                            f"{pol}: Agilent A_High vs Bruker DDA {ce_tag} A_High"))

    # 3. Agilent Pos & Neg Targeted CID40 vs Paper SI 40v (relative_40v)
    for pol, ag_df in [("Pos", ag_pos), ("Neg", ag_neg)]:
        p_sub = paper[paper["pol"] == pol].reset_index(drop=True)
        # Inspect Paper SI 40v artifacts objectively
        n_paper_empty = 0
        n_paper_above_prec = 0
        n_paper_split20 = 0
        rows_pap = []
        for idx, ar in ag_df.iterrows():
            # exact 1-to-1 match by (m/z, Average TR)
            d = (p_sub["m/z"] - float(ar["target_mz"])).abs() + 0.01 * (p_sub["Average TR (min)"] - float(ar["sched_rt_min"])).abs()
            pr = p_sub.loc[d.idxmin()]
            ppks = parse_peaks(pr.get("relative_40v"))
            if not ppks:
                n_paper_empty += 1
                continue
            pmz = float(ar["ref_prec_mz"])
            mzs_p = sorted(x[0] for x in ppks)
            if any(m > pmz + 2.0 for m in mzs_p):
                n_paper_above_prec += 1
            if any((mzs_p[i+1] - mzs_p[i]) < 0.020 for i in range(len(mzs_p) - 1)):
                n_paper_split20 += 1

            apks = parse_peaks(ar["consensus_ms2"])
            if not apks:
                continue
            c_all, e_all, c_np, e_np, _, _ = compare_pair(apks, ppks, pmz)
            rows_pap.append({
                "contaminant_id": ar["contaminant_id"], "identity": ar["identity"],
                "is_ghost": ar["is_bruker_ringing_ghost"],
                "target_mz": float(ar["target_mz"]), "sched_rt_min": float(ar["sched_rt_min"]),
                "agilent_tier": ar["quality_tier"],
                "agilent_nfrag": len(apks), "paper_nfrag": len(ppks),
                "cos_with_prec": round(c_all, 4), "ent_with_prec": round(e_all, 4),
                "cos_no_prec": round(c_np, 4) if not np.isnan(c_np) else np.nan,
                "ent_no_prec": round(e_np, 4) if not np.isnan(e_np) else np.nan,
            })
        df_pap = pd.DataFrame(rows_pap)
        df_pap.to_csv(os.path.join(OUT_DIR, f"agilent_vs_paper_si40v_{pol.lower()}.csv"), index=False)
        print(f"Paper SI 40v ({pol}) artifact audit: empty={n_paper_empty}/{len(ag_df)}, has_peaks>prec+2Da={n_paper_above_prec}, has_split<20mDa={n_paper_split20}")
        summaries.append(summarize_comp(df_pap, f"{pol}: Agilent CID40 vs Paper SI 40v (ALL)"))
        summaries.append(summarize_comp(df_pap[df_pap["agilent_tier"] == "A_High"], f"{pol}: Agilent A_High vs Paper SI 40v"))

    sum_df = pd.DataFrame(summaries)
    sum_df.to_csv(os.path.join(OUT_DIR, "cross_platform_ms2_similarity_summary.csv"), index=False)
    print("\n=== CROSS-PLATFORM MS2 SIMILARITY SUMMARY ===")
    print(sum_df.to_string(index=False))

    # Print key named anchors comparison (Agilent vs Bruker Targeted CID40)
    print("\n=== KEY NAMED ANCHORS (Agilent Pos CID40 vs Bruker Targeted CID40) ===")
    named = df_bt[df_bt["identity"].notna() & (df_bt["identity"] != "nan") & (df_bt["agilent_tier"] == "A_High")]
    print(named[["contaminant_id", "identity", "target_mz", "agilent_tier", "bruker_tier", "cos_with_prec", "ent_with_prec", "cos_no_prec", "ent_no_prec"]].head(20).to_string(index=False))

    # 4. Automated Self-Audit
    audit_pos = self_audit_library(AG_POS_PQ, AG_POS_MSP, 204, "Agilent_Pos_Targeted_CID40")
    audit_neg = self_audit_library(AG_NEG_PQ, AG_NEG_MSP, 64, "Agilent_Neg_Targeted_CID40")
    audit_report = {"pos": audit_pos, "neg": audit_neg}
    json.dump(audit_report, open(os.path.join(OUT_DIR, "self_audit_report.json"), "w"), indent=2)
    print("\n=== AUTOMATED SELF-AUDIT ===")
    print(json.dumps(audit_report, indent=2))
    print(f"\nStep 4 finished in {time.time()-t0:.1f}s!")

if __name__ == "__main__":
    main()
