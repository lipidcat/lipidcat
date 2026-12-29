import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import json
import glob
import numpy as np
import pandas as pd

BASE_OUT = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf")
STAGEA = os.path.join(BASE_OUT, "stageA_pilot")
STAGEB = os.path.join(BASE_OUT, "stageB_full")

VALID_TIERS = {"A_High", "B1_Chimeric", "B2_LowFrag", "C_LowSignal", "D_NoMS2"}


def audit_ms2_table(path, msp_path=None):
    df = pd.read_parquet(path)
    bn = os.path.basename(path)
    issues = []
    # 1. Tiers mutually exclusive & valid
    tcounts = df["quality_tier"].value_counts(dropna=False).to_dict()
    bad_tiers = set(tcounts.keys()) - VALID_TIERS
    if bad_tiers:
        issues.append(f"Invalid tiers: {bad_tiers}")
    if sum(tcounts.values()) != len(df):
        issues.append("Tier counts do not sum to total rows")

    # 2. Check >prec+2.0 Da, <20 mDa split peaks, and A_High misclassification
    n_gt_prec2 = 0
    n_split20 = 0
    n_bad_ahigh = 0
    n_empty_nonD = 0
    for _, r in df.iterrows():
        pts = json.loads(r["consensus_ms2"])
        pmz = float(r["precursor_mz"])
        tier = r["quality_tier"]
        if not pts:
            if tier != "D_NoMS2":
                n_empty_nonD += 1
            continue
        mzs = np.array([p[0] for p in pts], dtype=np.float64)
        ints = np.array([p[1] for p in pts], dtype=np.float64)
        if np.any(mzs > pmz + 2.001):
            n_gt_prec2 += 1
        if len(mzs) >= 2 and np.any(np.diff(np.sort(mzs)) < 0.020):
            n_split20 += 1
        if tier == "A_High":
            tot = ints.sum()
            prec_iso = ints[(mzs >= pmz - 0.5) & (mzs <= pmz + 2.5)].sum()
            non_prec_gt5 = int(np.sum(((mzs < pmz - 0.5) | (mzs > pmz + 2.5)) & (ints >= 5.0)))
            if (tot > 0 and prec_iso / tot >= 0.80 and non_prec_gt5 <= 1) or len(mzs) < 2 or (pd.notna(r["precursor_purity"]) and r["precursor_purity"] < 0.70):
                n_bad_ahigh += 1

    # 3. Check MSP parity if provided
    n_msp = None
    if msp_path and os.path.exists(msp_path):
        with open(msp_path, "r", encoding="utf-8") as f:
            n_msp = sum(1 for line in f if line.startswith("NAME:"))
        expected_msp = int(sum(1 for s in df["consensus_ms2"] if len(json.loads(s)) > 0))
        if n_msp != expected_msp:
            issues.append(f"MSP count {n_msp} != non-empty parquet rows {expected_msp}")

    # 4. Check CSV parity
    csv_path = path.replace(".parquet", ".csv")
    if os.path.exists(csv_path):
        cdf = pd.read_csv(csv_path)
        if len(cdf) != len(df):
            issues.append(f"CSV rows {len(cdf)} != parquet rows {len(df)}")

    status = "PASS" if (not issues and n_gt_prec2 == 0 and n_split20 == 0 and n_bad_ahigh == 0 and n_empty_nonD == 0) else "FAIL"
    print(f"  [{status}] {bn:38s}: N={len(df):4d} | MSP={n_msp} | >prec+2={n_gt_prec2} | <20mDa={n_split20} | bad_AHigh={n_bad_ahigh} | tiers={tcounts}")
    for iss in issues:
        print(f"       ISSUE: {iss}")
    return status == "PASS"


def main():
    all_ok = True
    print("=== SELF-AUDIT: Stage A Ringing Ghosts & MS2 ===")
    ring = pd.read_csv(os.path.join(STAGEA, "bruker_10_ringing_ghosts_qehf_check.csv"))
    sA = json.load(open(os.path.join(STAGEA, "stageA_summary.json")))
    v_csv = int(ring["vanished_on_orbitrap"].sum())
    v_json = int(sA["ringing_ghosts"]["vanished_count"])
    print(f"  Ringing ghosts vanished: CSV={v_csv}/{len(ring)}, JSON={v_json}/{len(ring)}")
    if v_csv != 10 or v_json != 10:
        all_ok = False
        print("    ISSUE: Ringing ghost count mismatch!")

    for fn in ["e27_pos_shcd20_ms2.parquet", "e27_pos_shcd40_ms2.parquet", "e27_neg_shcd20_ms2.parquet", "e27_neg_shcd40_ms2.parquet"]:
        p = os.path.join(STAGEA, fn)
        if os.path.exists(p):
            all_ok &= audit_ms2_table(p)

    print("\n=== SELF-AUDIT: Stage B Aligned MS1 ===")
    for pol in ["pos", "neg"]:
        p = os.path.join(STAGEB, f"qehf_{pol}_aligned_ms1.parquet")
        if not os.path.exists(p):
            print(f"  [MISSING] {p}")
            all_ok = False
            continue
        df = pd.read_parquet(p)
        cdf = pd.read_csv(p.replace(".parquet", ".csv"))
        gap_n = int(((df["mz"] > 212.01) & (df["mz"] < 219.99)).sum()) if pol == "pos" else 0
        ok = (len(df) == len(cdf)) and (gap_n == 0)
        all_ok &= ok
        print(f"  [{'PASS' if ok else 'FAIL'}] qehf_{pol}_aligned_ms1: N={len(df)} (CSV={len(cdf)}) | gap[212-220]={gap_n} | batch_class={df['batch_class'].value_counts().to_dict()}")
        print(f"         sHCD20 tiers on all MS1: {df['ms2_tier_shcd20'].value_counts().to_dict()}")
        print(f"         sHCD40 tiers on all MS1: {df['ms2_tier_shcd40'].value_counts().to_dict()}")

    print("\n=== SELF-AUDIT: Stage B Consensus MS2 Libraries ===")
    for pol in ["pos", "neg"]:
        for ce in ["shcd20", "shcd40"]:
            p = os.path.join(STAGEB, f"qehf_{pol}_{ce}_library.parquet")
            m = os.path.join(STAGEB, f"qehf_{pol}_{ce}_library.msp")
            if not os.path.exists(p):
                print(f"  [MISSING] {p}")
                all_ok = False
                continue
            all_ok &= audit_ms2_table(p, msp_path=m)

    print(f"\nOVERALL SELF-AUDIT: {'ALL PASS' if all_ok else 'ISSUES DETECTED'}")
    if not all_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
