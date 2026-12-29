import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os, json
import numpy as np
import pandas as pd

IN_DIR = str(_REPO_ROOT / "processed_data/lipid_cat_eppendorf_v1/inputs")

print("=== 1. BRUKER 2023 CLEANED MS2 AUDIT ===")
pq = pd.read_parquet(os.path.join(IN_DIR, "bruker_2023_cleaned_ms2.parquet"))
csv = pd.read_csv(os.path.join(IN_DIR, "bruker_2023_cleaned_ms2.csv"))
print(f"Rows: parquet={len(pq)}, csv={len(csv)}")
print("Cols:", list(pq.columns))
print("Ghost counts:", pq["is_ringing_ghost"].value_counts(dropna=False).to_dict())
print("Polarity x CE x Tier (non-ghost):")
ng = pq[~pq["is_ringing_ghost"].astype(bool)]
print(ng.groupby(["polarity", "collision_energy", "quality_tier"]).size().unstack(fill_value=0).to_string())

n_split20, n_above2, n_unsorted, n_bp_not100, n_empty, n_bad_b2, n_pur_notnan = 0, 0, 0, 0, 0, 0, 0
for _, r in pq.iterrows():
    if pd.notna(r["precursor_purity"]):
        n_pur_notnan += 1
    pmz = float(r["precursor_mz"])
    pks = json.loads(r["consensus_ms2"]) if isinstance(r["consensus_ms2"], str) else list(r["consensus_ms2"])
    if not pks:
        n_empty += 1
        continue
    mzs = np.array([float(x[0]) for x in pks])
    ints = np.array([float(x[1]) for x in pks])
    if len(mzs) >= 2 and np.any(np.diff(mzs) < 0):
        n_unsorted += 1
    mzs_s = np.sort(mzs)
    if len(mzs_s) >= 2 and np.any(np.diff(mzs_s) < 0.020):
        n_split20 += 1
    if np.any(mzs > pmz + 2.001):
        n_above2 += 1
    if abs(float(ints.max()) - 100.0) > 0.05:
        n_bp_not100 += 1
    iso_mask = (mzs >= pmz - 0.5) & (mzs <= pmz + 2.5)
    iso_frac = float(ints[iso_mask].sum() / ints.sum())
    n_non_iso_gt5 = int(np.sum((~iso_mask) & (ints >= 5.0)))
    if r["quality_tier"] == "A_High" and iso_frac > 0.85 and n_non_iso_gt5 <= 1:
        n_bad_b2 += 1

print(f"Artifacts: split<20mDa={n_split20}, >prec+2Da={n_above2}, unsorted={n_unsorted}, bp!=100={n_bp_not100}, empty={n_empty}, badA_B2={n_bad_b2}, purity_not_NaN={n_pur_notnan}")
print("source_era values:", pq["source_era"].value_counts(dropna=False).to_dict())

print("\n=== 2. SPLASH STANDARDS ALL ADDUCTS AUDIT ===")
sp = pd.read_csv(os.path.join(IN_DIR, "splash_standards_all_adducts.csv"))
print(f"Rows={len(sp)}, unique standards={sp['standard_name'].nunique()}, cols={list(sp.columns)}")
print("Standards list:", sorted(sp["standard_name"].unique()))
print("Adducts by pol:", sp.groupby(["polarity", "adduct"]).size().to_dict())
print("Any NaN in theoretical_mz or neutral_exact_mass:", sp[["theoretical_mz", "neutral_exact_mass"]].isna().sum().to_dict())

print("\n=== 3. PAPER SOLVENT CONTAMINANTS S1-S3 AUDIT ===")
sv = pd.read_csv(os.path.join(IN_DIR, "paper_solvent_contaminants_S1_S3.csv"))
print(f"Rows={len(sv)}, cols={list(sv.columns)}")
print("By solvent x polarity:")
print(sv.groupby(["solvent", "polarity"]).size().unstack(fill_value=0).to_string())
print("Any NaN in mz/rt:", sv[["mz", "rt_min"]].isna().sum().to_dict())
