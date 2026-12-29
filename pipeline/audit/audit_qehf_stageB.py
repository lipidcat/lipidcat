import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os, json
import numpy as np
import pandas as pd
import ms_entropy

QE_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf")
STAGEA = os.path.join(QE_DIR, "stageA_pilot")
STAGEB = os.path.join(QE_DIR, "stageB_full")
BRUKER_TGT = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")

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

def audit_ms2_parquet_and_msp(pq_path, msp_path=None):
    df = pd.read_parquet(pq_path)
    cdf = pd.read_csv(pq_path.replace(".parquet", ".csv"))
    vc = df["quality_tier"].value_counts(dropna=False).to_dict()
    n_split20, n_above2, n_empty, n_b1_viol, n_b2_viol = 0, 0, 0, 0, 0
    for _, r in df.iterrows():
        pmz = float(r["precursor_mz"])
        tier = r["quality_tier"]
        pks = json.loads(r["consensus_ms2"]) if isinstance(r["consensus_ms2"], str) else list(r["consensus_ms2"])
        if not pks:
            n_empty += 1
            continue
        mzs = np.sort(np.array([float(x[0]) for x in pks]))
        ints = np.array([float(x[1]) for x in pks])
        if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
            n_split20 += 1
        if np.any(mzs > pmz + 2.001):
            n_above2 += 1
        mzs_raw = np.array([float(x[0]) for x in pks])
        iso_mask = (mzs_raw >= pmz - 0.5) & (mzs_raw <= pmz + 2.5)
        iso_frac = float(np.sum(ints[iso_mask]) / np.sum(ints))
        n_non_iso_gt5 = int(np.sum((~iso_mask) & (ints >= 5.0)))
        if tier == "A_High":
            if iso_frac >= 0.80 and n_non_iso_gt5 <= 1:
                n_b2_viol += 1
            if pd.notna(r["precursor_purity"]) and float(r["precursor_purity"]) < 0.70:
                n_b1_viol += 1
    out = f"pq={len(df)} csv={len(cdf)} tiers={vc} sum_ok={sum(vc.values())==len(df)} | PQ: split<20={n_split20} >prec+2={n_above2} empty={n_empty} badA_B1={n_b1_viol} badA_B2={n_b2_viol}"
    if msp_path:
        msp = parse_msp(msp_path)
        ms, ma, mm, mb = 0, 0, 0, 0
        for e in msp:
            h, pks = e["headers"], e["peaks"]
            if int(h.get("NUM PEAKS", -1)) != len(pks): mm += 1
            pmz = float(h.get("PRECURSORMZ", "nan"))
            if np.isnan(pmz): mb += 1; continue
            mzs = np.sort(np.array([p[0] for p in pks]))
            if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020): ms += 1
            if len(mzs) >= 1 and np.any(mzs > pmz + 2.001): ma += 1
        out += f" | MSP={len(msp)} split<20={ms} >prec+2={ma} num_mm={mm} bad_prec={mb}"
    return out

print("=== 1. STAGE A RE-AUDIT (UPDATED FILES) ===")
for fn in ["e27_pos_shcd20_ms2.parquet", "e27_pos_shcd40_ms2.parquet", "e27_neg_shcd20_ms2.parquet", "e27_neg_shcd40_ms2.parquet"]:
    print(f"  {fn}: {audit_ms2_parquet_and_msp(os.path.join(STAGEA, fn))}")

ghost_df = pd.read_csv(os.path.join(STAGEA, "bruker_10_ringing_ghosts_qehf_check.csv"))
stA_json = json.load(open(os.path.join(STAGEA, "stageA_summary.json"), encoding="utf-8"))
print(f"  Stage A ghosts vanished: csv={ghost_df['vanished_on_orbitrap'].sum()}/{len(ghost_df)}, json={stA_json['ringing_ghosts']['vanished_count']}/{stA_json['ringing_ghosts']['total_checked']}")

print("\n=== 2. STAGE B MS2 PARQUET + CSV + MSP AUDIT ===")
for fn in [
    "qehf_pos_shcd20_library",
    "qehf_pos_shcd40_library",
    "qehf_neg_shcd20_library",
    "qehf_neg_shcd40_library",
]:
    pq = os.path.join(STAGEB, f"{fn}.parquet")
    msp = os.path.join(STAGEB, f"{fn}.msp")
    print(f"  {fn}: {audit_ms2_parquet_and_msp(pq, msp)}")

print("\n=== 3. STAGE B MS1 ALIGNED & PAPER UBQ RECALL AUDIT ===")
for pol in ["pos", "neg"]:
    p = os.path.join(STAGEB, f"qehf_{pol}_aligned_ms1.parquet")
    df = pd.read_parquet(p)
    print(f"\n  [{pol.upper()} MS1] shape={df.shape}")
    print("    cols:", list(df.columns))
    for col in ["batch_class", "ubiquity_class", "class", "category", "blank_coverage", "ms2_tier", "quality_tier"]:
        if col in df.columns:
            vc = df[col].value_counts(dropna=False).to_dict()
            print(f"    {col} (sum={sum(vc.values())}): {vc}")
    if pol == "pos":
        in_gap = ((df["mz"] >= 212.0) & (df["mz"] <= 220.0)).sum()
        print(f"    m/z min={df['mz'].min():.4f}, max={df['mz'].max():.4f}, in [212,220]={in_gap}")

    # Check recall CSV if present
    rec_cands = [f for f in os.listdir(STAGEB) if pol in f.lower() and "ubq" in f.lower() and f.endswith(".csv")]
    for rc in rec_cands:
        rdf = pd.read_csv(os.path.join(STAGEB, rc))
        hit_col = [c for c in rdf.columns if "matched" in c.lower() or "fid" in c.lower()][0]
        n_hit = rdf[hit_col].notna().sum()
        if "is_ringing_ghost" in rdf.columns:
            ng = rdf[~rdf["is_ringing_ghost"].astype(bool)]
            print(f"    {rc}: total={len(rdf)}, hit={n_hit}; non_ghost={len(ng)}, hit={ng[hit_col].notna().sum()}")
        else:
            print(f"    {rc}: total={len(rdf)}, hit={n_hit}")
        if pol == "neg":
            p164 = rdf[rdf["Contaminant_ID"] == "P0164"] if "Contaminant_ID" in rdf.columns else pd.DataFrame()
            if len(p164):
                print("    P0164 row:", p164.to_dict(orient="records"))

print("\n=== 4. STAGE B CROSS-PLATFORM MS2 SUMMARY CHECK ===")
cmp_p = os.path.join(STAGEB, "stageB_cross_platform_ms2_summary.csv")
if os.path.exists(cmp_p):
    print(pd.read_csv(cmp_p).to_string())

# Independent recompute Pos sHCD40 vs Bruker Tgt CID40
q40 = pd.read_parquet(os.path.join(STAGEB, "qehf_pos_shcd40_library.parquet"))
bt = pd.read_parquet(BRUKER_TGT)
bt_ok = bt[bt["consensus_ms2"].apply(lambda x: len(json.loads(x)) > 0)].copy()

def cosine_sim(p1, p2, tol=0.02):
    if not p1 or not p2: return np.nan
    a1, a2 = np.array(p1, float), np.array(p2, float)
    n1, n2 = np.linalg.norm(a1[:,1]), np.linalg.norm(a2[:,1])
    if n1 == 0 or n2 == 0: return np.nan
    pairs = [(a1[i,1]*a2[j,1], i, j) for i in range(len(a1)) for j in range(len(a2)) if abs(a1[i,0]-a2[j,0])<=tol]
    pairs.sort(reverse=True)
    u1, u2, dot = set(), set(), 0.0
    for prod, i, j in pairs:
        if i not in u1 and j not in u2: u1.add(i); u2.add(j); dot += prod
    return float(dot/(n1*n2))

def ent_sim(p1, p2, tol=0.02):
    if not p1 or not p2: return np.nan
    return float(ms_entropy.calculate_unweighted_entropy_similarity(np.array(p1, np.float32), np.array(p2, np.float32), ms2_tolerance_in_da=tol, clean_spectra=True))

for label, min_mz in [("Full", 0.0), ("ge85Da", 85.0)]:
    cw, ew, cn, en = [], [], [], []
    qmzs, qrts, qbps = q40["precursor_mz"].values, q40["rt_min"].values, q40["max_ms2_bp"].values
    for _, br in bt_ok.iterrows():
        bmz = float(br["ms1_mz"]) if pd.notna(br["ms1_mz"]) else float(br["obs_prec_mz"])
        brt = float(br["apex_rt_min"])
        cand = np.where((np.abs(qmzs - bmz)/bmz*1e6 <= 20.0) & (np.abs(qrts - brt) <= 0.6))[0]
        if len(cand) == 0: continue
        best = cand[np.argmax(qbps[cand])]
        qpks = [(m, i) for m, i in json.loads(q40.iloc[best]["consensus_ms2"]) if m >= min_mz]
        bpks = [(m, i) for m, i in json.loads(br["consensus_ms2"]) if m >= min_mz]
        if qpks and bpks:
            cw.append(cosine_sim(qpks, bpks)); ew.append(ent_sim(qpks, bpks))
        qnp = [(m, i) for m, i in qpks if not (-0.5 <= m - bmz <= 2.5)]
        bnp = [(m, i) for m, i in bpks if not (-0.5 <= m - bmz <= 2.5)]
        if qnp and bnp:
            cn.append(cosine_sim(qnp, bnp)); en.append(ent_sim(qnp, bnp))
    print(f"Independent StageB Pos sHCD40 vs Bruker Tgt ({label}): n={len(cw)} Cos={np.nanmedian(cw):.3f}/Ent={np.nanmedian(ew):.3f} | NoPrec n={len(cn)} Cos={np.nanmedian(cn):.3f}/Ent={np.nanmedian(en):.3f}")
