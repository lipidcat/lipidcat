import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, sys, json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stageA_analyze import compare_ms2_libs, parse_peaks_any, BRUKER_TGT40, BRUKER_DDA_POS, BRUKER_DDA_NEG
from ms2_consensus import cosine_sim, entropy_sim

B = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full")
q_pos20 = pd.read_parquet(os.path.join(B, "qehf_pos_shcd20_library.parquet"))
q_pos40 = pd.read_parquet(os.path.join(B, "qehf_pos_shcd40_library.parquet"))
q_neg20 = pd.read_parquet(os.path.join(B, "qehf_neg_shcd20_library.parquet"))
q_neg40 = pd.read_parquet(os.path.join(B, "qehf_neg_shcd40_library.parquet"))

b_tgt = pd.read_parquet(BRUKER_TGT40)
b_tgt_ok = b_tgt[b_tgt["status"] == "ok"].copy()
b_dp = pd.read_parquet(BRUKER_DDA_POS)
b_dn = pd.read_parquet(BRUKER_DDA_NEG)

pairs = [
    ("Pos_StageB_sHCD40_vs_Bruker_Tgt_CID40", q_pos40, b_tgt_ok, "obs_prec_mz", "apex_rt_min", "consensus_ms2"),
    ("Pos_StageB_sHCD20_vs_Bruker_Tgt_CID40", q_pos20, b_tgt_ok, "obs_prec_mz", "apex_rt_min", "consensus_ms2"),
    ("Pos_StageB_sHCD20_vs_Bruker_DDA_CID20", q_pos20, b_dp[(b_dp["ce"] == "CID20") & (b_dp["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
    ("Pos_StageB_sHCD40_vs_Bruker_DDA_CID40", q_pos40, b_dp[(b_dp["ce"] == "CID40") & (b_dp["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
    ("Neg_StageB_sHCD40_vs_Bruker_DDA_CID40", q_neg40, b_dn[(b_dn["ce"] == "CID40") & (b_dn["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
    ("Neg_StageB_sHCD20_vs_Bruker_DDA_CID20", q_neg20, b_dn[(b_dn["ce"] == "CID20") & (b_dn["status"] == "ok")], "precursor_mz", "rt_min", "consensus_ms2"),
]

rows = []
for name, qdf, rdf, mcol, rcol, scol in pairs:
    cdf = compare_ms2_libs(qdf, rdf, mcol, rcol, scol)
    cdf.to_csv(os.path.join(B, f"ms2_cmp_{name}.csv"), index=False)
    qidx = qdf.set_index("ms2_id")
    c85_all, e85_all, c85_np, e85_np = [], [], [], []
    for _, r in cdf.iterrows():
        qs = [p for p in parse_peaks_any(qidx.loc[r["qehf_id"], "consensus_ms2"]) if p[0] >= 85.0]
        bs = [p for p in parse_peaks_any(rdf.loc[int(r["ref_idx"]), scol]) if p[0] >= 85.0]
        if qs and bs:
            c1, _ = cosine_sim(qs, bs, tol=0.02, remove_prec=None)
            e1 = entropy_sim(qs, bs, tol=0.02, remove_prec=None)
            c2, _ = cosine_sim(qs, bs, tol=0.02, remove_prec=r["ref_mz"], prec_mode="iso")
            e2 = entropy_sim(qs, bs, tol=0.02, remove_prec=r["ref_mz"], prec_mode="iso")
            c85_all.append(c1); e85_all.append(e1); c85_np.append(c2); e85_np.append(e2)
    a_only = cdf[cdf["qehf_tier"] == "A_High"]
    rec = {
        "comparison": name, "n_pairs": len(cdf), "n_A_High": len(a_only),
        "full_cos": round(float(cdf["cos_with_prec"].median()), 3),
        "full_ent": round(float(cdf["ent_with_prec"].median()), 3),
        "full_np_cos": round(float(cdf["cos_no_prec_iso"].median()), 3),
        "full_np_ent": round(float(cdf["ent_no_prec_iso"].median()), 3),
        "ge85_cos": round(float(np.nanmedian(c85_all)), 3),
        "ge85_ent": round(float(np.nanmedian(e85_all)), 3),
        "ge85_np_cos": round(float(np.nanmedian(c85_np)), 3),
        "ge85_np_ent": round(float(np.nanmedian(e85_np)), 3),
    }
    rows.append(rec)
    print(f"{name:40s} n={rec['n_pairs']:3d} (A={rec['n_A_High']:3d}) | Full: Cos={rec['full_cos']:.3f} Ent={rec['full_ent']:.3f} (NoPrec {rec['full_np_cos']:.3f}/{rec['full_np_ent']:.3f}) | >=85Da: Cos={rec['ge85_cos']:.3f} Ent={rec['ge85_ent']:.3f} (NoPrec {rec['ge85_np_cos']:.3f}/{rec['ge85_np_ent']:.3f})")

pd.DataFrame(rows).to_csv(os.path.join(B, "stageB_cross_platform_ms2_summary.csv"), index=False)

neg_ms1 = pd.read_parquet(os.path.join(B, "qehf_neg_aligned_ms1.parquet"))
p164 = neg_ms1[(np.abs(neg_ms1["mz"] - 283.6304) / 283.6304 * 1e6 <= 20) & (np.abs(neg_ms1["rt_min"] - 7.59) <= 0.8)]
print(f"\nNeg P0164 (283.6304 @ 7.59m, Agilent-flagged Bruker Neg ghost) in QE HF 4-batch Neg MS1: {len(p164)} hits")

# Also check the 4 missed Neg UBQ and 9 missed non-ghost Pos UBQ in Stage B
pref = pd.read_csv(str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv"))
is_pos = pref["Ion adduct"].astype(str).str.contains(r"\]\+|\]2\+", regex=True)
for pol, sub_p, ms1_p in [("Pos", pref[is_pos], os.path.join(B, "qehf_pos_aligned_ms1.parquet")), ("Neg", pref[~is_pos], os.path.join(B, "qehf_neg_aligned_ms1.parquet"))]:
    m = pd.read_parquet(ms1_p)
    samp = m[m["n_batches_present"] >= 1]
    smz, srt = samp["mz"].values, samp["rt_min"].values
    missed = []
    for _, r in sub_p.iterrows():
        hit = np.any((np.abs(smz - float(r["m/z"])) / float(r["m/z"]) * 1e6 <= 20.0) & (np.abs(srt - float(r["Average TR (min)"])) <= 0.8))
        if not hit:
            missed.append((r["Contaminant ID"], float(r["m/z"]), float(r["Average TR (min)"]), r["Ion adduct"]))
    print(f"Stage B missed {pol} UBQ ({len(missed)}): {missed}")

print("\nBatch reproducibility of Stage B MS2 libraries:")
for nm, df in [("Pos sHCD20", q_pos20), ("Pos sHCD40", q_pos40), ("Neg sHCD20", q_neg20), ("Neg sHCD40", q_neg40)]:
    print(f"  {nm:12s}: total={len(df):3d} | n_batches_ms2={df['n_batches_ms2'].value_counts().sort_index().to_dict()} | Paper UBQ matched={(df['paper_ubq_id']!='').sum()}")
