import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os, json
import numpy as np
import pandas as pd
import ms_entropy

EX_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris")
STEP2 = os.path.join(EX_DIR, "step2_ms1")
STEP3 = os.path.join(EX_DIR, "step3_ms2")
STEP4 = os.path.join(EX_DIR, "step4_cross_lc_compare")
QE_B = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full")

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
                    ku = k.strip().upper()
                    cur["headers"][ku] = v.strip()
                    if ku == "NUM PEAKS":
                        in_peaks = True
            else:
                parts = s.split()
                if len(parts) >= 2:
                    cur["peaks"].append((float(parts[0]), float(parts[1])))
    if cur["headers"] or cur["peaks"]:
        entries.append(cur)
    return entries

print("=== 1. EXPLORIS STEP 3 MS2 PARQUET / CSV / MSP INDEPENDENT AUDIT ===")
ms2_pqs = sorted([f for f in os.listdir(STEP3) if f.endswith(".parquet") and ("library" in f or "master" in f or "e27" in f or "e30" in f)])
print("MS2 parquet files:", ms2_pqs)
msp_files = sorted([f for f in os.listdir(STEP3) if f.endswith(".msp")])
print("MSP files:", msp_files)

for pq_fn in ms2_pqs:
    pq_p = os.path.join(STEP3, pq_fn)
    df = pd.read_parquet(pq_p)
    csv_p = pq_p.replace(".parquet", ".csv")
    cdf = pd.read_csv(csv_p) if os.path.exists(csv_p) else None
    if "quality_tier" not in df.columns:
        print(f"  [SKIP non-library] {pq_fn} shape={df.shape}")
        continue
    vc = df["quality_tier"].value_counts(dropna=False).to_dict()
    prec_col = "precursor_mz" if "precursor_mz" in df.columns else ("target_mz" if "target_mz" in df.columns else [c for c in df.columns if "mz" in c.lower()][0])
    spec_col = "consensus_ms2" if "consensus_ms2" in df.columns else [c for c in df.columns if "ms2" in c.lower()][0]

    n_nonempty, n_split20, n_above2, n_rf226, n_b1_viol, n_b2_viol, n_empty_nonD = 0, 0, 0, 0, 0, 0, 0
    for _, r in df.iterrows():
        pmz = float(r[prec_col])
        tier = r["quality_tier"]
        raw = r[spec_col]
        pks = json.loads(raw) if isinstance(raw, str) else (list(raw) if raw is not None else [])
        if not pks:
            if tier != "D_NoMS2":
                n_empty_nonD += 1
            continue
        n_nonempty += 1
        mzs = np.sort(np.array([float(x[0]) for x in pks]))
        ints = np.array([float(x[1]) for x in pks])
        if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
            n_split20 += 1
        if np.any(mzs > pmz + 2.001):
            n_above2 += 1
        if np.any((mzs >= 226.75) & (mzs <= 226.84)):
            n_rf226 += 1
        mzs_raw = np.array([float(x[0]) for x in pks])
        iso_mask = (mzs_raw >= pmz - 0.5) & (mzs_raw <= pmz + 2.5)
        iso_frac = float(np.sum(ints[iso_mask]) / np.sum(ints))
        n_non_iso_gt5 = int(np.sum((~iso_mask) & (ints >= 5.0)))
        if tier == "A_High":
            if iso_frac >= 0.85 and n_non_iso_gt5 <= 1:
                n_b2_viol += 1
            if "precursor_purity" in df.columns and pd.notna(r["precursor_purity"]) and float(r["precursor_purity"]) < 0.70:
                n_b1_viol += 1
    print(f"\n  [{pq_fn}] rows={len(df)}, csv={len(cdf) if cdf is not None else None}, non-empty={n_nonempty}")
    print(f"    tiers={vc} (sum={sum(vc.values())}, 100%={sum(vc.values())==len(df)})")
    print(f"    PQ: split<20={n_split20}, >prec+2={n_above2}, RF226={n_rf226}, empty_nonD={n_empty_nonD}, badA_B1={n_b1_viol}, badA_B2={n_b2_viol}")

for mfn in msp_files:
    msp = parse_msp(os.path.join(STEP3, mfn))
    ms, ma, mrf, mm, mb = 0, 0, 0, 0, 0
    for e in msp:
        h, pks = e["headers"], e["peaks"]
        if int(h.get("NUM PEAKS", -1)) != len(pks): mm += 1
        pmz = float(h.get("PRECURSORMZ", "nan"))
        if np.isnan(pmz): mb += 1; continue
        mzs = np.sort(np.array([p[0] for p in pks]))
        if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020): ms += 1
        if len(mzs) >= 1 and np.any(mzs > pmz + 2.001): ma += 1
        if len(mzs) >= 1 and np.any((mzs >= 226.75) & (mzs <= 226.84)): mrf += 1
    print(f"  [MSP {mfn}] entries={len(msp)}, split<20={ms}, >prec+2={ma}, RF226={mrf}, num_mm={mm}, bad_prec={mb}")

print("\n=== 2. EXPLORIS STEP 2 MS1 & BLANK CAVEAT AUDIT ===")
for fn in sorted(os.listdir(STEP2)):
    if fn.endswith(".parquet") and "aligned" in fn:
        df = pd.read_parquet(os.path.join(STEP2, fn))
        print(f"  [{fn}] shape={df.shape}")
        print("    cols:", list(df.columns))
        for c in df.columns:
            if "blank" in c.lower():
                print(f"    {c}: {df[c].value_counts(dropna=False).to_dict()}")
        if "pos" in fn.lower():
            in_gap = ((df["mz"] >= 212.0) & (df["mz"] <= 219.0)).sum()
            print(f"    m/z min={df['mz'].min():.4f}, max={df['mz'].max():.4f}, in [212,219]={in_gap}")

print("\n=== 3. EXPLORIS STEP 4 GHOSTS, RECALL, RT MAPPING & MS2 COMPARISON ===")
print("Step4 files:", sorted(os.listdir(STEP4)))
g_path = os.path.join(STEP4, "bruker_ringing_ghosts_exploris_audit.csv")
if os.path.exists(g_path):
    gdf = pd.read_csv(g_path)
    print("\nGhost audit CSV:")
    print(gdf.to_string())

cmp_p = os.path.join(STEP4, "cross_instrument_ms2_summary.csv")
if os.path.exists(cmp_p):
    print("\nReported cross_instrument_ms2_summary.csv:")
    print(pd.read_csv(cmp_p).to_string())

# Independent recompute Exploris Pos Master A_High vs QE HF StageB Pos sHCD40 A_High
ex_pos_fn = [f for f in ms2_pqs if "pos" in f.lower() and "master" in f.lower()][0]
ex_pos = pd.read_parquet(os.path.join(STEP3, ex_pos_fn))
qe_pos = pd.read_parquet(os.path.join(QE_B, "qehf_pos_shcd40_library.parquet"))
ex_ah = ex_pos[ex_pos["quality_tier"] == "A_High"].copy()
qe_ah = qe_pos[qe_pos["quality_tier"] == "A_High"].copy()
ex_mz_col = "precursor_mz" if "precursor_mz" in ex_ah.columns else "target_mz"

def cosine_sim(p1, p2, tol=0.02):
    a1, a2 = np.array(p1, float), np.array(p2, float)
    n1, n2 = np.linalg.norm(a1[:,1]), np.linalg.norm(a2[:,1])
    if n1==0 or n2==0: return np.nan
    pairs = [(a1[i,1]*a2[j,1], i, j) for i in range(len(a1)) for j in range(len(a2)) if abs(a1[i,0]-a2[j,0])<=tol]
    pairs.sort(reverse=True)
    u1, u2, dot = set(), set(), 0.0
    for prod, i, j in pairs:
        if i not in u1 and j not in u2: u1.add(i); u2.add(j); dot += prod
    return float(dot/(n1*n2))

def ent_sim(p1, p2, tol=0.02):
    return float(ms_entropy.calculate_unweighted_entropy_similarity(np.array(p1, np.float32), np.array(p2, np.float32), ms2_tolerance_in_da=tol, clean_spectra=True))

# Match by exact mass (<=15 ppm) and best MS2 similarity (cross-LC, no RT prior!)
qmzs = qe_ah["precursor_mz"].values
cw, ew, cn, en = [], [], [], []
for _, er in ex_ah.iterrows():
    emz = float(er[ex_mz_col])
    ep = json.loads(er["consensus_ms2"])
    cand = np.where(np.abs(qmzs - emz)/emz*1e6 <= 15.0)[0]
    if len(cand) == 0: continue
    # pick best cosine among exact-mass candidates
    best_c, best_e, best_j = -1.0, np.nan, None
    for j in cand:
        qp = json.loads(qe_ah.iloc[j]["consensus_ms2"])
        c = cosine_sim(ep, qp)
        if c > best_c:
            best_c = c; best_e = ent_sim(ep, qp); best_j = j
    cw.append(best_c); ew.append(best_e)
    qp = json.loads(qe_ah.iloc[best_j]["consensus_ms2"])
    epn = [(m,i) for m,i in ep if not (-0.5 <= m - emz <= 2.5)]
    qpn = [(m,i) for m,i in qp if not (-0.5 <= m - emz <= 2.5)]
    if epn and qpn:
        cn.append(cosine_sim(epn, qpn)); en.append(ent_sim(epn, qpn))
print(f"\nIndependent Exploris Pos Master A_High vs QEHF StageB sHCD40 A_High (n={len(cw)}): WithPrec Cos={np.nanmedian(cw):.4f}/Ent={np.nanmedian(ew):.4f} | NoPrec (n={len(cn)}) Cos={np.nanmedian(cn):.4f}/Ent={np.nanmedian(en):.4f}")
