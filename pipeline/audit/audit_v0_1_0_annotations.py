import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, inchi

ANN_DIR = str(_REPO_ROOT / "processed_data/lipid_cat_eppendorf_v1/annotations")

print("=== 1. PAPER STRUCTURES ENRICHED & UNIQUE 33 COMPOUNDS (RDKit CHECK) ===")
df = pd.read_csv(os.path.join(ANN_DIR, "paper_structures_enriched.csv"))
uc = pd.read_csv(os.path.join(ANN_DIR, "paper_unique_compounds_33.csv"))
print(f"paper_structures_enriched: {df.shape}, cols={list(df.columns)}")
print(f"paper_unique_compounds_33: {uc.shape}, unique_compounds={len(uc)}")

# Check 21 endogenous lipid mimics (13 NAH + 8 FA)
mimics = uc[uc["is_endogenous_lipid_mimic"].astype(bool)]
exog = uc[~uc["is_endogenous_lipid_mimic"].astype(bool)]
print(f"Endogenous mimics: total={len(mimics)}, by class={mimics['chemical_class'].value_counts().to_dict()}")
print(f"  Mimic actions: {mimics['recommended_action'].value_counts(dropna=False).to_dict()}")
print(f"Exogenous: total={len(exog)}, by class={exog['chemical_class'].value_counts().to_dict()}")
print(f"  Exogenous actions: {exog['recommended_action'].value_counts(dropna=False).to_dict()}")

# RDKit validation on every non-blank SMILES / InChIKey
n_smi, n_bad_smi, n_bad_formula, n_bad_mass, n_bad_ik = 0, 0, 0, 0, 0
for idx, r in uc.iterrows():
    smi = r.get("smiles", "")
    if pd.isna(smi) or str(smi).strip() == "":
        continue
    n_smi += 1
    mol = Chem.MolFromSmiles(str(smi).strip())
    if mol is None:
        n_bad_smi += 1
        print("  BAD SMILES:", r["structural_name"], smi)
        continue
    rd_form = rdMolDescriptors.CalcMolFormula(mol)
    rd_mass = Descriptors.ExactMolWt(mol)
    rd_ik = inchi.MolToInchiKey(mol)
    if str(r["neutral_formula"]).strip() != rd_form:
        n_bad_formula += 1
        print("  FORMULA MISMATCH:", r["structural_name"], r["neutral_formula"], "vs RDKit", rd_form)
    if abs(float(r["exact_neutral_mass"]) - rd_mass) >= 0.001:
        n_bad_mass += 1
        print("  MASS MISMATCH:", r["structural_name"], r["exact_neutral_mass"], "vs RDKit", rd_mass)
    if str(r["inchikey"]).strip() != rd_ik:
        n_bad_ik += 1
        print("  INCHIKEY MISMATCH:", r["structural_name"], r["inchikey"], "vs RDKit", rd_ik)

print(f"RDKit check: n_with_smiles={n_smi}/{len(uc)}, bad_smi={n_bad_smi}, bad_formula={n_bad_formula}, bad_mass(>=1mDa)={n_bad_mass}, bad_inchikey={n_bad_ik}")

# Check Orbitrap <5 ppm verification on ion table
ppm_cols = [c for c in df.columns if "ppm" in c.lower()]
print("Ion table ppm cols:", ppm_cols)
for c in ppm_cols:
    vals = df[c].dropna().abs()
    print(f"  {c}: non-null={len(vals)}/{len(df)}, <=5ppm={(vals<=5.0).sum()}, max={vals.max():.2f}")

print("\n=== 2. KELLER 2008 PUTATIVE MATCHES ===")
kdf = pd.read_csv(os.path.join(ANN_DIR, "keller2008_putative_matches.csv"))
print(f"Rows={len(kdf)}, cols={list(kdf.columns)}")
print("annotation_level values:", kdf["annotation_level"].value_counts(dropna=False).to_dict())
kppm = [c for c in kdf.columns if "ppm" in c.lower()][0]
print(f"max |{kppm}| = {kdf[kppm].abs().max():.3f} ppm (>5ppm count={(kdf[kppm].abs()>5.0).sum()})")

print("\n=== 3. NEW FEATURES KNOWN ADDUCT LINKS ===")
ndf = pd.read_csv(os.path.join(ANN_DIR, "new_features_known_adduct_links.csv"))
print(f"Rows={len(ndf)}, cols={list(ndf.columns)}")
print("polarity counts:", ndf["polarity"].value_counts(dropna=False).to_dict())
nppm = [c for c in ndf.columns if "ppm" in c.lower()][0]
print(f"max |{nppm}| = {ndf[nppm].abs().max():.3f} ppm")
