import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os, json, re
import numpy as np
import pandas as pd
import ms_entropy

AG_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent")
BRUKER_TGT = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")
BRUKER_DDA_NEG = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_neg_e2027_library.parquet")
PAPER_MS1 = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")

def parse_msp(path):
    entries = []
    cur = {"headers": {}, "peaks": []}
    in_peaks = False
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                if cur["headers"] or cur["peaks"]:
                    entries.append(cur)
                    cur = {"headers": {}, "peaks": []}
                    in_peaks = False
                continue
            if not in_peaks:
                if ":" in s:
                    k, v = s.split(":", 1)
                    k_u = k.strip().upper()
                    cur["headers"][k_u] = v.strip()
                    if k_u == "NUM PEAKS":
                        in_peaks = True
            else:
                parts = s.split()
                if len(parts) >= 2:
                    cur["peaks"].append((float(parts[0]), float(parts[1])))
    if cur["headers"] or cur["peaks"]:
        entries.append(cur)
    return entries

print("=== 1. AGILENT MS2 PARQUET / CSV / MSP INDEPENDENT AUDIT ===")
for pol, pq_name, msp_name, exp_n in [
    ("Pos", "agilent_pos_targeted_cid40_library.parquet", "Agilent6546_Eppendorf_Pos_Targeted_CID40.msp", 204),
    ("Neg", "agilent_neg_targeted_cid40_library.parquet", "Agilent6546_Eppendorf_Neg_Targeted_CID40.msp", 64),
]:
    pq_path = os.path.join(AG_DIR, "step3_targeted_ms2", pq_name)
    csv_path = pq_path.replace(".parquet", ".csv")
    msp_path = os.path.join(AG_DIR, "step3_targeted_ms2", msp_name)
    df = pd.read_parquet(pq_path)
    cdf = pd.read_csv(csv_path)
    msp = parse_msp(msp_path)
    print(f"\n[{pol}] parquet={len(df)}, csv={len(cdf)}, msp={len(msp)}, expected={exp_n}")
    print("  Cols:", list(df.columns))
    tier_col = "quality_tier" if "quality_tier" in df.columns else [c for c in df.columns if "tier" in c.lower()][0]
    vc = df[tier_col].value_counts(dropna=False).to_dict()
    print(f"  Tiers: {vc} (sum={sum(vc.values())}, 100%={sum(vc.values())==len(df)})")

    prec_col = "precursor_mz" if "precursor_mz" in df.columns else ("target_mz" if "target_mz" in df.columns else [c for c in df.columns if "mz" in c.lower()][0])
    spec_col = "consensus_ms2" if "consensus_ms2" in df.columns else [c for c in df.columns if "ms2" in c.lower()][0]

    # Parquet checks
    pq_split20, pq_above2, pq_empty, pq_b2_viol, pq_b1_viol, pq_c_viol = 0, 0, 0, 0, 0, 0
    for idx, r in df.iterrows():
        pmz = float(r[prec_col])
        tier = r[tier_col]
        pks = json.loads(r[spec_col]) if isinstance(r[spec_col], str) else list(r[spec_col])
        if not pks:
            pq_empty += 1
            continue
        mzs = np.sort(np.array([float(x[0]) for x in pks]))
        ints = np.array([float(x[1]) for x in pks])
        if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
            pq_split20 += 1
        if np.any(mzs > pmz + 2.001):
            pq_above2 += 1
        # Check mutual exclusivity / rule consistency
        mzs_raw = np.array([float(x[0]) for x in pks])
        iso_mask = (mzs_raw >= pmz - 0.5) & (mzs_raw <= pmz + 2.5)
        iso_frac = float(np.sum(ints[iso_mask]) / np.sum(ints))
        n_non_iso_gt5 = int(np.sum((~iso_mask) & (ints >= 5.0)))
        if tier == "A_High":
            if iso_frac > 0.85 and n_non_iso_gt5 <= 1:
                pq_b2_viol += 1
            if "precursor_purity" in df.columns and pd.notna(r["precursor_purity"]) and float(r["precursor_purity"]) < 0.70:
                pq_b1_viol += 1

    # MSP checks
    msp_split20, msp_above2, msp_num_mismatch, msp_bad_prec = 0, 0, 0, 0
    for ei, e in enumerate(msp):
        h = e["headers"]
        pks = e["peaks"]
        if int(h.get("NUM PEAKS", -1)) != len(pks):
            msp_num_mismatch += 1
        pmz = float(h.get("PRECURSORMZ", "nan"))
        if np.isnan(pmz):
            msp_bad_prec += 1
            continue
        mzs = np.sort(np.array([p[0] for p in pks]))
        if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
            msp_split20 += 1
        if len(mzs) >= 1 and np.any(mzs > pmz + 2.001):
            msp_above2 += 1

    print(f"  PQ:  split<20mDa={pq_split20}, >prec+2Da={pq_above2}, empty={pq_empty}, A_High_B2viol={pq_b2_viol}, A_High_B1viol={pq_b1_viol}")
    print(f"  MSP: split<20mDa={msp_split20}, >prec+2Da={msp_above2}, numpeaks_mismatch={msp_num_mismatch}, bad_prec={msp_bad_prec}")

    # Check if any 59.0609 background-dominated spectra are in A_High
    if pol == "Pos":
        bg59_ahigh = []
        for idx, r in df[df[tier_col] == "A_High"].iterrows():
            pks = json.loads(r[spec_col]) if isinstance(r[spec_col], str) else list(r[spec_col])
            tot = sum(x[1] for x in pks)
            i59 = sum(x[1] for x in pks if abs(x[0] - 59.0609) <= 0.02)
            if tot > 0 and i59 / tot > 0.50:
                bg59_ahigh.append((r.get("contaminant_id", r.get("Contaminant_ID", idx)), round(float(r[prec_col]),4), round(i59/tot, 3), len(pks)))
        print(f"  Pos A_High spectra with >50% TIC at m/z 59.0609: {len(bg59_ahigh)} -> {bg59_ahigh[:10]}")

print("\n=== 2. AGILENT MS1, CALIBRATION, RT MAPPING, GHOSTS & BLANK CAVEATS ===")
pos_ms1 = pd.read_parquet(os.path.join(AG_DIR, "step2_ms1", "agilent_pos_aligned_ms1.parquet"))
neg_ms1 = pd.read_parquet(os.path.join(AG_DIR, "step2_ms1", "agilent_neg_aligned_ms1.parquet"))
print("Pos MS1 shape:", pos_ms1.shape, "cols:", list(pos_ms1.columns))
print("Neg MS1 shape:", neg_ms1.shape, "cols:", list(neg_ms1.columns))

recall = pd.read_csv(os.path.join(AG_DIR, "step2_ms1", "ubq_ms1_recall.csv"))
print("\nubq_ms1_recall.csv shape:", recall.shape, "cols:", list(recall.columns))
if "polarity" in recall.columns:
    pol_col = "polarity"
else:
    pol_col = [c for c in recall.columns if "pol" in c.lower()][0]
print("Recall polarity split:", recall[pol_col].value_counts(dropna=False).to_dict())
for pval in recall[pol_col].unique():
    sub = recall[recall[pol_col] == pval]
    print(f"  {pval}: n={len(sub)}")
    for c in recall.columns:
        if any(k in c.lower() for k in ["eic", "feat", "match", "found", "detect", "recall", "ghost"]):
            if sub[c].dtype == bool or sub[c].nunique() <= 3:
                print(f"    {c}: {sub[c].value_counts(dropna=False).to_dict()}")

ghosts = pd.read_csv(os.path.join(AG_DIR, "step2_ms1", "ringing_ghost_audit.csv"))
print("\nringing_ghost_audit.csv:")
print(ghosts.to_string())

rt_map = json.load(open(os.path.join(AG_DIR, "step2_ms1", "rt_mapping_agilent_vs_bruker.json"), encoding="utf-8"))
print("\nRT mapping JSON keys:", list(rt_map.keys()))
for k in rt_map:
    if not isinstance(rt_map[k], (list, dict)) or len(rt_map[k]) <= 10:
        print(f"  {k}: {rt_map[k]}")

print("\n=== 3. INDEPENDENT MS2 SIMILARITY VERIFICATION (AGILENT vs BRUKER) ===")
cmp_sum = pd.read_csv(os.path.join(AG_DIR, "step4_comparison", "cross_platform_ms2_similarity_summary.csv"))
print("Reported cross_platform_ms2_similarity_summary.csv:")
print(cmp_sum.to_string())

def cosine_sim(p1, p2, tol=0.02):
    if not p1 or not p2: return np.nan
    a1 = np.array(p1, dtype=float); a2 = np.array(p2, dtype=float)
    n1, n2 = np.linalg.norm(a1[:,1]), np.linalg.norm(a2[:,1])
    if n1 == 0 or n2 == 0: return np.nan
    pairs = []
    for i in range(len(a1)):
        for j in range(len(a2)):
            if abs(a1[i,0] - a2[j,0]) <= tol:
                pairs.append((a1[i,1]*a2[j,1], i, j))
    pairs.sort(reverse=True)
    u1, u2, dot = set(), set(), 0.0
    for prod, i, j in pairs:
        if i not in u1 and j not in u2:
            u1.add(i); u2.add(j); dot += prod
    return float(dot / (n1 * n2))

def ent_sim(p1, p2, tol=0.02):
    if not p1 or not p2: return np.nan
    a1 = np.array(p1, dtype=np.float32); a2 = np.array(p2, dtype=np.float32)
    return float(ms_entropy.calculate_unweighted_entropy_similarity(a1, a2, ms2_tolerance_in_da=tol, clean_spectra=True))

def filt(pks, pmz, no_prec=False, min_mz=0.0):
    res = [(float(m), float(i)) for m, i in pks if float(i) > 0 and float(m) >= min_mz]
    if no_prec:
        res = [(m, i) for m, i in res if not (-0.5 <= (m - pmz) <= 2.5)]
    return res

# Independently verify Pos A_High vs Bruker Tgt CID40
ag_pos = pd.read_parquet(os.path.join(AG_DIR, "step3_targeted_ms2", "agilent_pos_targeted_cid40_library.parquet"))
br_tgt = pd.read_parquet(BRUKER_TGT)
br_ah = br_tgt[(br_tgt["status"] == "ok") & (~br_tgt["chimeric_flag"].fillna(False).astype(bool)) & (~br_tgt["low_frag_flag"].fillna(False).astype(bool))].copy()
ag_ah = ag_pos[ag_pos["quality_tier"] == "A_High"].copy()

ag_mz_col = "precursor_mz" if "precursor_mz" in ag_ah.columns else "target_mz"
ag_rt_col = "apex_rt_min" if "apex_rt_min" in ag_ah.columns else "paper_rt_min"

for label, min_mz in [("Pos_Full", 0.0), ("Pos_ge85Da", 85.0)]:
    cw, ew, cn, en = [], [], [], []
    for _, ar in ag_ah.iterrows():
        amz = float(ar[ag_mz_col])
        art = float(ar.get("paper_rt_min", ar.get("sched_rt_min", ar[ag_rt_col])))
        apks = json.loads(ar["consensus_ms2"])
        bmzs = np.where(pd.notna(br_ah["ms1_mz"]), br_ah["ms1_mz"], br_ah["obs_prec_mz"]).astype(float)
        brts = br_ah["apex_rt_min"].values.astype(float)
        cand = np.where((np.abs(bmzs - amz)/amz*1e6 <= 25.0) & (np.abs(brts - art) <= 0.8))[0]
        if len(cand) == 0: continue
        best = cand[np.argmin(np.abs(bmzs[cand]-amz)/amz*1e6 + 20.0*np.abs(brts[cand]-art))]
        bpks = json.loads(br_ah.iloc[best]["consensus_ms2"])
        p1w, p2w = filt(apks, amz, False, min_mz), filt(bpks, amz, False, min_mz)
        if p1w and p2w:
            cw.append(cosine_sim(p1w, p2w)); ew.append(ent_sim(p1w, p2w))
        p1n, p2n = filt(apks, amz, True, min_mz), filt(bpks, amz, True, min_mz)
        if p1n and p2n:
            cn.append(cosine_sim(p1n, p2n)); en.append(ent_sim(p1n, p2n))
    print(f"Independent {label}: n_w={len(cw)} Cos={np.nanmedian(cw):.4f}/Ent={np.nanmedian(ew):.4f} | n_n={len(cn)} Cos={np.nanmedian(cn):.4f}/Ent={np.nanmedian(en):.4f}")

# Independently verify Neg A_High vs Bruker DDA CID40
ag_neg = pd.read_parquet(os.path.join(AG_DIR, "step3_targeted_ms2", "agilent_neg_targeted_cid40_library.parquet"))
br_dn = pd.read_parquet(BRUKER_DDA_NEG)
br_dn40 = br_dn[(br_dn["ce"].astype(str).str.contains("40")) & (br_dn["status"] == "ok") & (~br_dn["chimeric_flag"].fillna(False).astype(bool)) & (~br_dn["low_frag_flag"].fillna(False).astype(bool))].copy()
ag_nah = ag_neg[ag_neg["quality_tier"] == "A_High"].copy()
cw, ew, cn, en = [], [], [], []
for _, ar in ag_nah.iterrows():
    amz = float(ar[ag_mz_col])
    art = float(ar.get("paper_rt_min", ar.get("sched_rt_min", ar[ag_rt_col])))
    apks = json.loads(ar["consensus_ms2"])
    bmzs = br_dn40["precursor_mz"].values.astype(float)
    brts = br_dn40["apex_rt_min"].values.astype(float)
    cand = np.where((np.abs(bmzs - amz)/amz*1e6 <= 25.0) & (np.abs(brts - art) <= 0.8))[0]
    if len(cand) == 0: continue
    best = cand[np.argmin(np.abs(bmzs[cand]-amz)/amz*1e6 + 20.0*np.abs(brts[cand]-art))]
    bpks = json.loads(br_dn40.iloc[best]["consensus_ms2"])
    p1w, p2w = filt(apks, amz, False, 0.0), filt(bpks, amz, False, 0.0)
    if p1w and p2w:
        cw.append(cosine_sim(p1w, p2w)); ew.append(ent_sim(p1w, p2w))
    p1n, p2n = filt(apks, amz, True, 0.0), filt(bpks, amz, True, 0.0)
    if p1n and p2n:
        cn.append(cosine_sim(p1n, p2n)); en.append(ent_sim(p1n, p2n))
print(f"Independent Neg_vs_BrukerDDA40: n_w={len(cw)} Cos={np.nanmedian(cw):.4f}/Ent={np.nanmedian(ew):.4f} | n_n={len(cn)} Cos={np.nanmedian(cn):.4f}/Ent={np.nanmedian(en):.4f}")
