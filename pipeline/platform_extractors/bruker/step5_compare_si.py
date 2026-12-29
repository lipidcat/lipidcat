import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, ast, json, math
import numpy as np
import pandas as pd
import ms_entropy as me

OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step5_compare")
os.makedirs(OUT_DIR, exist_ok=True)

REF_MS2_CSV = str(_REPO_ROOT / "target_lists/02_Bruker_MS2_Reference_Tables/Bruker_Eppendorf_UBQ_MS2_Reference.csv")
TGT_PARQUET = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")
DDA_POS_PARQUET = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_pos_e2027_library.parquet")
DDA_NEG_PARQUET = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_neg_e2027_library.parquet")
MS1_MATCH_CSV = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/paper_204pos_ubq_match.csv")

def parse_peaks_str(s):
    if pd.isna(s):
        return []
    s = str(s).strip()
    if not s or s == "No data" or s == "[]":
        return []
    try:
        pts = json.loads(s)
    except Exception:
        try:
            pts = ast.literal_eval(s)
        except Exception:
            return []
    return [(float(m), float(i)) for m, i in pts if float(i) > 0]

def to_clean_array(peaks, min_rel=0.0):
    if not peaks:
        return np.zeros((0, 2), dtype=np.float32)
    arr = np.array(peaks, dtype=np.float32)
    max_i = float(arr[:, 1].max())
    if max_i <= 0:
        return np.zeros((0, 2), dtype=np.float32)
    arr[:, 1] = arr[:, 1] / max_i * 100.0
    if min_rel > 0:
        arr = arr[arr[:, 1] >= min_rel]
    return arr

def cosine_sim(p1, p2, tol=0.02, remove_prec=None):
    a = to_clean_array(p1, min_rel=0.5)
    b = to_clean_array(p2, min_rel=0.5)
    if remove_prec is not None:
        a = a[np.abs(a[:, 0] - remove_prec) > 0.5]
        b = b[np.abs(b[:, 0] - remove_prec) > 0.5]
    if len(a) == 0 or len(b) == 0:
        return np.nan, 0
    # Greedy bipartite matching within tol
    used_b = set()
    dot = 0.0
    n_match = 0
    # sort pairs by intensity product descending
    cands = []
    for i in range(len(a)):
        for j in range(len(b)):
            if abs(a[i, 0] - b[j, 0]) <= tol:
                cands.append((a[i, 1] * b[j, 1], i, j))
    cands.sort(reverse=True)
    used_a = set()
    for prod, i, j in cands:
        if i not in used_a and j not in used_b:
            used_a.add(i)
            used_b.add(j)
            dot += prod
            n_match += 1
    denom = float(np.linalg.norm(a[:, 1]) * np.linalg.norm(b[:, 1]))
    return (dot / denom if denom > 0 else 0.0), n_match

def entropy_sim(p1, p2, tol=0.02, remove_prec=None):
    a = to_clean_array(p1, min_rel=0.5)
    b = to_clean_array(p2, min_rel=0.5)
    if remove_prec is not None:
        a = a[np.abs(a[:, 0] - remove_prec) > 0.5]
        b = b[np.abs(b[:, 0] - remove_prec) > 0.5]
    if len(a) == 0 or len(b) == 0:
        return np.nan
    try:
        return float(me.calculate_unweighted_entropy_similarity(
            me.clean_spectrum(a, min_ms2_difference_in_da=0.02),
            me.clean_spectrum(b, min_ms2_difference_in_da=0.02),
            ms2_tolerance_in_da=tol,
        ))
    except Exception:
        return np.nan

def spectrum_diagnostics(peaks, prec_mz):
    if not peaks:
        return {"n_peaks": 0, "n_split_20mDa": 0, "n_above_prec": 0, "n_gt5pct": 0, "prec_frac": np.nan, "top3": ""}
    arr = to_clean_array(peaks)
    mzs = np.sort(arr[:, 0])
    n_split = int(np.sum(np.diff(mzs) < 0.02))
    n_above = int(np.sum(arr[:, 0] > prec_mz + 2.0))
    n_gt5 = int(np.sum(arr[:, 1] >= 5.0))
    p_frac = float(arr[np.abs(arr[:, 0] - prec_mz) <= 0.5, 1].sum() / arr[:, 1].sum()) if arr[:, 1].sum() > 0 else np.nan
    top_idx = np.argsort(arr[:, 1])[-3:][::-1]
    top3 = "; ".join(f"{arr[i,0]:.4f}({arr[i,1]:.0f}%)" for i in top_idx)
    return {"n_peaks": len(arr), "n_split_20mDa": n_split, "n_above_prec": n_above, "n_gt5pct": n_gt5, "prec_frac": round(p_frac, 3), "top3": top3}

def main():
    ref = pd.read_csv(REF_MS2_CSV)
    tgt = pd.read_parquet(TGT_PARQUET)
    dda_pos = pd.read_parquet(DDA_POS_PARQUET) if os.path.exists(DDA_POS_PARQUET) else pd.DataFrame()
    dda_neg = pd.read_parquet(DDA_NEG_PARQUET) if os.path.exists(DDA_NEG_PARQUET) else pd.DataFrame()

    is_pos = ref["Ion adduct"].astype(str).str.contains(r"\]\+|\]2\+", regex=True)
    pos_ref = ref[is_pos].copy().reset_index(drop=True)
    neg_ref = ref[~is_pos].copy().reset_index(drop=True)

    # === 1. POS 3-way comparison: 2024 Targeted CID40 vs 2024 DDA CID40 vs Paper SI 40v (and 20v) ===
    rows = []
    for _, r in pos_ref.iterrows():
        cid = r["Contaminant ID"]
        pmz = float(r["m/z"])
        prt = float(r["Average TR (min)"])
        adduct = str(r["Ion adduct"])
        name = str(r["Structural Identity (if available)"]).replace("\n", " ")

        p_si40 = parse_peaks_str(r.get("relative_40v", r.get("40v")))
        p_si20 = parse_peaks_str(r.get("relative_20v", r.get("20v")))

        # Match 2024 Targeted CID40
        cand_t = tgt[(np.abs(tgt["target_mz"] - pmz) <= 0.025) & (np.abs(tgt["sched_rt_min"] - prt) <= 1.2)]
        p_tgt40, t_meta = [], {}
        if len(cand_t) > 0:
            best_t = cand_t.sort_values("max_ms2_bp", ascending=False).iloc[0]
            p_tgt40 = parse_peaks_str(best_t["consensus_ms2"])
            t_meta = best_t.to_dict()

        # Match 2024 DDA CID40 & CID20
        p_dda40, d40_meta = [], {}
        p_dda20, d20_meta = [], {}
        if len(dda_pos) > 0:
            c40 = dda_pos[(dda_pos["ce"] == "CID40") & (np.abs(dda_pos["precursor_mz"] - pmz) / pmz * 1e6 <= 25) & (np.abs(dda_pos["rt_min"] - prt) <= 0.8)]
            if len(c40) > 0:
                b40 = c40.sort_values("max_ms2_bp", ascending=False).iloc[0]
                p_dda40 = parse_peaks_str(b40["consensus_ms2"])
                d40_meta = b40.to_dict()
            c20 = dda_pos[(dda_pos["ce"] == "CID20") & (np.abs(dda_pos["precursor_mz"] - pmz) / pmz * 1e6 <= 25) & (np.abs(dda_pos["rt_min"] - prt) <= 0.8)]
            if len(c20) > 0:
                b20 = c20.sort_values("max_ms2_bp", ascending=False).iloc[0]
                p_dda20 = parse_peaks_str(b20["consensus_ms2"])
                d20_meta = b20.to_dict()

        d_si40 = spectrum_diagnostics(p_si40, pmz)
        d_tgt40 = spectrum_diagnostics(p_tgt40, pmz)
        d_dda40 = spectrum_diagnostics(p_dda40, pmz)

        cos_tgt_si, nm_tgt_si = cosine_sim(p_tgt40, p_si40)
        ent_tgt_si = entropy_sim(p_tgt40, p_si40)
        cos_tgt_si_noprec, _ = cosine_sim(p_tgt40, p_si40, remove_prec=pmz)

        cos_tgt_dda, nm_tgt_dda = cosine_sim(p_tgt40, p_dda40)
        ent_tgt_dda = entropy_sim(p_tgt40, p_dda40)

        cos_dda_si, _ = cosine_sim(p_dda40, p_si40)
        ent_dda_si = entropy_sim(p_dda40, p_si40)

        cos_dda20_si20, _ = cosine_sim(p_dda20, p_si20)
        ent_dda20_si20 = entropy_sim(p_dda20, p_si20)

        rows.append({
            "Contaminant_ID": cid, "mz": pmz, "rt_paper": prt, "adduct": adduct, "name": name,
            "has_si40": len(p_si40) > 0, "has_tgt40": len(p_tgt40) > 0, "has_dda40": len(p_dda40) > 0,
            "has_si20": len(p_si20) > 0, "has_dda20": len(p_dda20) > 0,
            "tgt_status": t_meta.get("status", "not_targeted"),
            "tgt_purity": t_meta.get("precursor_purity", np.nan),
            "tgt_snr": t_meta.get("ms2_snr", np.nan),
            "tgt_low_frag": t_meta.get("low_frag_flag", False),
            "tgt_n_peaks": d_tgt40["n_peaks"], "tgt_split": d_tgt40["n_split_20mDa"], "tgt_top3": d_tgt40["top3"],
            "si40_n_peaks": d_si40["n_peaks"], "si40_split": d_si40["n_split_20mDa"], "si40_top3": d_si40["top3"],
            "dda40_purity": d40_meta.get("precursor_purity", np.nan), "dda40_top3": d_dda40["top3"],
            "cos_tgt_vs_si40": round(cos_tgt_si, 3) if pd.notna(cos_tgt_si) else np.nan,
            "ent_tgt_vs_si40": round(ent_tgt_si, 3) if pd.notna(ent_tgt_si) else np.nan,
            "cos_tgt_vs_si40_noprec": round(cos_tgt_si_noprec, 3) if pd.notna(cos_tgt_si_noprec) else np.nan,
            "n_match_tgt_si40": nm_tgt_si,
            "cos_tgt_vs_dda40": round(cos_tgt_dda, 3) if pd.notna(cos_tgt_dda) else np.nan,
            "ent_tgt_vs_dda40": round(ent_tgt_dda, 3) if pd.notna(ent_tgt_dda) else np.nan,
            "cos_dda_vs_si40": round(cos_dda_si, 3) if pd.notna(cos_dda_si) else np.nan,
            "ent_dda_vs_si40": round(ent_dda_si, 3) if pd.notna(ent_dda_si) else np.nan,
            "ent_dda20_vs_si20": round(ent_dda20_si20, 3) if pd.notna(ent_dda20_si20) else np.nan,
        })

    cdf = pd.DataFrame(rows)
    cdf.to_csv(os.path.join(OUT_DIR, "pos_3way_ms2_comparison.csv"), index=False)

    print("=== POS 3-WAY COMPARISON SUMMARY (204 Paper Pos UBQ) ===")
    print(f"Coverage: SI40={cdf['has_si40'].sum()}/204 | 2024_Tgt40={cdf['has_tgt40'].sum()}/204 (ok={(cdf['tgt_status']=='ok').sum()}) | 2024_DDA40={cdf['has_dda40'].sum()}/204 | 2024_DDA20={cdf['has_dda20'].sum()}/204")
    both_ts = cdf[cdf["has_tgt40"] & cdf["has_si40"]]
    ok_ts = both_ts[both_ts["tgt_status"] == "ok"]
    print(f"\n2024 Targeted CID40 vs Paper SI 40v (n={len(both_ts)}, ok={len(ok_ts)}):")
    print(f"  All pairs:    median Cosine={both_ts['cos_tgt_vs_si40'].median():.3f}, median Entropy={both_ts['ent_tgt_vs_si40'].median():.3f} | Ent>=0.7: {(both_ts['ent_tgt_vs_si40']>=0.7).sum()}, Ent<0.4: {(both_ts['ent_tgt_vs_si40']<0.4).sum()}")
    print(f"  OK pairs:     median Cosine={ok_ts['cos_tgt_vs_si40'].median():.3f}, median Entropy={ok_ts['ent_tgt_vs_si40'].median():.3f} | Ent>=0.7: {(ok_ts['ent_tgt_vs_si40']>=0.7).sum()}, Ent<0.4: {(ok_ts['ent_tgt_vs_si40']<0.4).sum()}")
    print(f"  Split-peak artifacts (<20 mDa): Paper SI40={both_ts['si40_split'].gt(0).sum()}/{len(both_ts)} (total split pairs={both_ts['si40_split'].sum()}) vs Our Consensus={both_ts['tgt_split'].gt(0).sum()}/{len(both_ts)}")
    print(f"  New spectra where Paper SI40 was MISSING: {(cdf['has_tgt40'] & ~cdf['has_si40'] & (cdf['tgt_status']=='ok')).sum()} OK targeted spectra")

    both_td = cdf[cdf["has_tgt40"] & cdf["has_dda40"] & (cdf["tgt_status"] == "ok")]
    print(f"\n2024 Targeted CID40 vs 2024 DDA CID40 (n={len(both_td)}):")
    print(f"  median Cosine={both_td['cos_tgt_vs_dda40'].median():.3f}, median Entropy={both_td['ent_tgt_vs_dda40'].median():.3f} | Ent>=0.7: {(both_td['ent_tgt_vs_dda40']>=0.7).sum()}")

    # Triangle audit: where 2024 Tgt & 2024 DDA AGREE (>=0.70) but DISAGREE with Paper SI40 (<0.50)!
    tri = cdf[(cdf["ent_tgt_vs_dda40"] >= 0.70) & (cdf["ent_tgt_vs_si40"] < 0.50)]
    print(f"\n=== TRIANGLE AUDIT: 2024 Tgt & DDA AGREE (>=0.70) but DISAGREE with Paper SI40 (<0.50): n={len(tri)} ===")
    if len(tri) > 0:
        print(tri[["Contaminant_ID", "mz", "rt_paper", "name", "tgt_purity", "ent_tgt_vs_dda40", "ent_tgt_vs_si40", "tgt_top3", "si40_top3"]].head(20).to_string(index=False))

    # Reverse audit: where 2024 Tgt is OK and disagrees with Paper SI40 (<0.40) even without DDA
    low_agree = cdf[(cdf["has_tgt40"]) & (cdf["has_si40"]) & (cdf["tgt_status"] == "ok") & (cdf["ent_tgt_vs_si40"] < 0.40)]
    print(f"\n=== LOW-AGREEMENT CASES (2024 Tgt OK vs Paper SI40, Entropy < 0.40): n={len(low_agree)} ===")
    if len(low_agree) > 0:
        print(low_agree[["Contaminant_ID", "mz", "rt_paper", "name", "tgt_purity", "tgt_low_frag", "ent_tgt_vs_si40", "ent_tgt_vs_dda40", "tgt_top3", "si40_top3"]].head(20).to_string(index=False))

    # Named compounds sanity check
    named = cdf[(cdf["name"] != "nan") & (cdf["name"] != "") & cdf["has_tgt40"]]
    print(f"\n=== NAMED COMPOUNDS CHECK (n={len(named)}) ===")
    print(named[["Contaminant_ID", "mz", "adduct", "name", "tgt_purity", "tgt_low_frag", "cos_tgt_vs_si40", "ent_tgt_vs_si40", "ent_tgt_vs_dda40"]].head(25).to_string(index=False))

    # === 2. NEG comparison: 2024 DDA Neg vs Paper SI Neg (64 rows) ===
    if len(dda_neg) > 0:
        nrows = []
        for _, r in neg_ref.iterrows():
            pmz, prt = float(r["m/z"]), float(r["Average TR (min)"])
            p_si40 = parse_peaks_str(r.get("relative_40v", r.get("40v")))
            p_si20 = parse_peaks_str(r.get("relative_20v", r.get("20v")))
            c40 = dda_neg[(dda_neg["ce"] == "CID40") & (np.abs(dda_neg["precursor_mz"] - pmz) / pmz * 1e6 <= 25) & (np.abs(dda_neg["rt_min"] - prt) <= 0.8)]
            p_d40 = parse_peaks_str(c40.sort_values("max_ms2_bp", ascending=False).iloc[0]["consensus_ms2"]) if len(c40) > 0 else []
            c20 = dda_neg[(dda_neg["ce"] == "CID20") & (np.abs(dda_neg["precursor_mz"] - pmz) / pmz * 1e6 <= 25) & (np.abs(dda_neg["rt_min"] - prt) <= 0.8)]
            p_d20 = parse_peaks_str(c20.sort_values("max_ms2_bp", ascending=False).iloc[0]["consensus_ms2"]) if len(c20) > 0 else []
            nrows.append({
                "Contaminant_ID": r["Contaminant ID"], "mz": pmz, "rt_paper": prt,
                "name": str(r["Structural Identity (if available)"]).replace("\n", " "),
                "has_si40": len(p_si40) > 0, "has_dda40": len(p_d40) > 0,
                "ent_40": round(entropy_sim(p_d40, p_si40), 3) if (p_d40 and p_si40) else np.nan,
                "ent_20": round(entropy_sim(p_d20, p_si20), 3) if (p_d20 and p_si20) else np.nan,
            })
        ndf = pd.DataFrame(nrows)
        ndf.to_csv(os.path.join(OUT_DIR, "neg_dda_vs_si_comparison.csv"), index=False)
        print(f"\n=== NEG DDA vs PAPER SI (64 Paper Neg UBQ) ===")
        print(f"  DDA40 matched: {ndf['has_dda40'].sum()}/64 | median Entropy40={ndf['ent_40'].median():.3f} | median Entropy20={ndf['ent_20'].median():.3f}")

if __name__ == "__main__":
    main()
