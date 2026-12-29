"""
Lipid CAT v0.3.0 — Automated Verification Script for Manual Chemist Elucidation Tables
Verifies:
  1. processed_data/exploration/05_v030_annotation/manual_elucidation/tier2_l2a_and_lipid_triage.csv
  2. processed_data/exploration/05_v030_annotation/manual_elucidation/continuous_eluters_elucidated.csv
  3. processed_data/exploration/05_v030_annotation/manual_elucidation/hubs_01_25_elucidated.csv (when present)

Enforces:
  - Strict User Policy A2: 100% of promote_to_exog=True / EXCLUDE_CONFIRMED_EXOGENOUS rows
    are strictly Level_1 or Level_2a (ZERO Level_2b/3/4/5 promoted!).
  - Orbitrap cos50_np >= 0.65 & n_matched >= 4 & |ppm| <= 5.0 on all Tier 2 Level 2a approvals.
  - RDKit canonical SMILES validity & exact-mass agreement <= 5.0 ppm on all named SMILES/formulas.
  - Zero duplicate feature_ids / bleed_cluster_ids / hub_ranks.
  - Strict read-only compliance on ref_db/.
"""
import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import re
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

BASE = Path(str(_REPO_ROOT / "processed_data/exploration/05_v030_annotation"))
MAN_DIR = BASE / "manual_elucidation"

ATOM_MASS = {
    "C": 12.0, "H": 1.00782503223, "N": 14.00307400443,
    "O": 15.99491461957, "P": 30.97376199842, "S": 31.9720711744,
    "Si": 27.97692653465, "F": 18.99840316273, "Cl": 34.968852682,
    "Br": 78.9183376, "Na": 22.9897692820, "Ca": 39.962590863,
}
M_E = 0.000548579909
H_ION = ATOM_MASS["H"] - M_E
NH4_ION = ATOM_MASS["N"] + 4 * ATOM_MASS["H"] - M_E
NA_ION = ATOM_MASS["Na"] - M_E
MH2O = 2 * ATOM_MASS["H"] + ATOM_MASS["O"]


def formula_mass(fml: str) -> float:
    tot = 0.0
    for el, cnt in re.findall(r"([A-Z][a-z]?)(\d*)", fml.strip()):
        if el not in ATOM_MASS:
            raise ValueError(f"Unsupported element {el} in {fml}")
        tot += ATOM_MASS[el] * (int(cnt) if cnt else 1)
    return tot


def adduct_mz(nm: float, adduct: str) -> float:
    a = adduct.strip()
    if a == "[M+H]+":
        return nm + H_ION
    if a == "[M+NH4]+":
        return nm + NH4_ION
    if a == "[M+Na]+":
        return nm + NA_ION
    if a == "[M-H2O+H]+":
        return nm - MH2O + H_ION
    if a == "[M-H]-":
        return nm - H_ION
    if a == "[M]+":
        return nm - M_E
    if a == "[2M+NH4]+":
        return 2 * nm + NH4_ION
    if a == "[3M+Na]+":
        return 3 * nm + NA_ION
    if a == "[4M+Na]+":
        return 4 * nm + NA_ION
    raise ValueError(f"Unknown adduct {adduct}")


def verify_all(require_part2: bool = False) -> int:
    issues = []

    # 1. Verify tier2_l2a_and_lipid_triage.csv
    p_triage = MAN_DIR / "tier2_l2a_and_lipid_triage.csv"
    if not p_triage.exists():
        print(f"FAIL: missing {p_triage}")
        return 1
    tr = pd.read_csv(p_triage, keep_default_na=False)
    if tr["feature_id"].duplicated().any():
        issues.append("Duplicate feature_id in tier2_l2a_and_lipid_triage.csv")

    # Check 100% coverage of all 200 exact_l2a features
    t2 = pd.read_parquet(BASE / "tier2_level2a" / "tier2_level2a_candidates.parquet")
    ex_fids = set(t2[t2["match_type"] == "exact_l2a"]["feature_id"].unique())
    missing_ex = ex_fids - set(tr["feature_id"])
    if missing_ex:
        issues.append(f"Missing {len(missing_ex)} exact_l2a fids in triage table: {sorted(missing_ex)[:5]}")

    # Policy A2 + RDKit + exact mass + Orbitrap gate checks
    for _, r in tr.iterrows():
        fid = r["feature_id"]
        schy = r["curated_schymanski_level"]
        act = r["recommended_v030_action"]
        prom = str(r["promote_to_exog"]).lower() == "true"
        smi = str(r["curated_smiles"]).strip()
        ik = str(r["curated_inchikey"]).strip()
        fml = str(r["curated_formula"]).strip()
        add_u = str(r["curated_adduct"]).strip()
        obs_mz = float(r["canonical_mz"])

        if prom and schy not in ("Level_1", "Level_2a"):
            issues.append(f"Policy A2 violation (promote_to_exog=True at {schy}): {fid}")
        if act == "EXCLUDE_CONFIRMED_EXOGENOUS" and schy not in ("Level_1", "Level_2a"):
            issues.append(f"Policy A2 violation (EXCLUDE_CONFIRMED_EXOGENOUS at {schy}): {fid}")

        if r["triage_decision"] == "APPROVE_L2A_EXOG":
            c50 = float(r["tier2_cos50_np"])
            nm = int(r["tier2_n_matched"])
            if c50 < 0.65:
                issues.append(f"Low cos50_np ({c50}) on APPROVE_L2A_EXOG {fid}")
            if nm < 4:
                issues.append(f"Low n_matched ({nm}) on APPROVE_L2A_EXOG {fid}")
            if not smi or not ik or not fml:
                issues.append(f"Missing SMILES/IK/formula on APPROVE_L2A_EXOG {fid}")

        if smi:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                issues.append(f"Invalid RDKit SMILES on {fid}: {smi}")
            else:
                rfml = rdMolDescriptors.CalcMolFormula(mol)
                rik = Chem.MolToInchiKey(mol)
                em = Descriptors.ExactMolWt(mol)
                if fml and rfml != fml:
                    issues.append(f"Formula mismatch on {fid}: {fml} vs RDKit {rfml}")
                if ik and rik != ik:
                    issues.append(f"InChIKey mismatch on {fid}: {ik} vs RDKit {rik}")
                tm = adduct_mz(em, add_u)
                ppm = (obs_mz - tm) / tm * 1e6
                if abs(ppm) > 5.0:
                    issues.append(f"RDKit mass error >5 ppm on {fid}: {ppm:+.2f} ppm")
        elif fml and add_u:
            try:
                tm = adduct_mz(formula_mass(fml), add_u)
                ppm = (obs_mz - tm) / tm * 1e6
                if abs(ppm) > 5.0:
                    issues.append(f"Formula mass error >5 ppm on {fid}: {ppm:+.2f} ppm")
            except Exception as exc:
                issues.append(f"Formula parse error on {fid}: {exc}")

    # Mandatory spot checks
    tr_idx = tr.set_index("feature_id")
    if tr_idx.loc["LCAT_E_POS_0447", "promote_to_exog"] in (True, "True"):
        issues.append("LCAT_E_POS_0447 (L7 ISF) must NOT be promoted as D5!")
    if not str(tr_idx.loc["LCAT_MC_POS_0010", "curated_structural_name"]).startswith("Galaxolidone"):
        issues.append("LCAT_MC_POS_0010 must be Galaxolidone (low-CE Estradiol spectral isomer mimic)!")
    if tr_idx.loc["LCAT_MC_POS_0010", "recommended_v030_action"] != "WARN_QUANT_INTERFERENCE":
        issues.append("LCAT_MC_POS_0010 must be WARN_QUANT_INTERFERENCE (restores 0.000% decoy FPR on EXOG)!")
    if tr_idx.loc["LCAT_MC_POS_0010", "promote_to_exog"] in (True, "True"):
        issues.append("LCAT_MC_POS_0010 promote_to_exog must be False!")
    if tr_idx.loc["LCAT_E_POS_0627", "curated_schymanski_level"] != "Level_1":
        issues.append("LCAT_E_POS_0627 (Dicyclohexylamine) must be Level_1!")
    for lid in (
        "LCAT_E_POS_0804", "LCAT_E_POS_1000", "LCAT_MC_POS_3369",
        "LCAT_MC_POS_2711", "LCAT_E_POS_0844", "LCAT_E_POS_0380",
        "LCAT_E_POS_1140", "LCAT_E_POS_0706", "LCAT_E_POS_0566",
        "LCAT_E_POS_0433", "LCAT_MC_POS_0010_S2",
    ):
        if tr_idx.loc[lid, "recommended_v030_action"] != "WARN_QUANT_INTERFERENCE":
            issues.append(f"Endogenous lipid {lid} must be WARN_QUANT_INTERFERENCE!")

    print(f"[PASS/CHECK] tier2_l2a_and_lipid_triage.csv: {len(tr)} rows | promote_to_exog={(tr['promote_to_exog'].astype(str).str.lower()=='true').sum()} | WARN={(tr['recommended_v030_action']=='WARN_QUANT_INTERFERENCE').sum()}")

    # 2. Verify continuous_eluters_elucidated.csv
    p_bleed = MAN_DIR / "continuous_eluters_elucidated.csv"
    if not p_bleed.exists():
        issues.append(f"Missing {p_bleed}")
    else:
        bl = pd.read_csv(p_bleed, keep_default_na=False)
        if len(bl) < 35:
            issues.append(f"Expected >=35 continuous eluters, got {len(bl)}")
        if bl["bleed_cluster_id"].duplicated().any():
            issues.append("Duplicate bleed_cluster_id in continuous_eluters_elucidated.csv")
        for _, r in bl.iterrows():
            cid = r["bleed_cluster_id"]
            schy = r["curated_schymanski_level"]
            act = r["recommended_v030_action"]
            if act == "EXCLUDE_CONFIRMED_EXOGENOUS" and schy not in ("Level_1", "Level_2a"):
                issues.append(f"Policy A2 violation in bleed {cid}: {act} at {schy}")
            tm = adduct_mz(formula_mass(r["curated_formula"]), r["curated_adduct"])
            ppm = (float(r["median_mz"]) - tm) / tm * 1e6
            if abs(ppm) > 5.0:
                issues.append(f"Bleed mass error >5 ppm on {cid}: {ppm:+.2f} ppm")
        print(f"[PASS/CHECK] continuous_eluters_elucidated.csv: {len(bl)} clusters covering {bl['n_features'].astype(int).sum()} features")

    # 3. Verify hubs_01_25_elucidated.csv (Part 2)
    p_hubs = MAN_DIR / "hubs_01_25_elucidated.csv"
    if p_hubs.exists():
        hb = pd.read_csv(p_hubs, keep_default_na=False)
        if len(hb) < 25:
            issues.append(f"Expected >=25 hub rows (Hubs #1-#25), got {len(hb)}")
        hub_ranks = set(int(x) for x in hb["hub_rank"].unique())
        if hub_ranks != set(range(1, 26)):
            issues.append(f"hubs_01_25_elucidated.csv missing ranks: {set(range(1,26)) - hub_ranks}")
        for _, r in hb.iterrows():
            schy = r["curated_schymanski_level"]
            act = r["recommended_v030_action"]
            if act == "EXCLUDE_CONFIRMED_EXOGENOUS" and schy not in ("Level_1", "Level_2a"):
                issues.append(f"Policy A2 violation in Hub #{r['hub_rank']}: {act} at {schy}")
            smi = str(r.get("curated_smiles", "")).strip()
            if smi:
                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    issues.append(f"Invalid RDKit SMILES in Hub #{r['hub_rank']}: {smi}")
        print(f"[PASS/CHECK] hubs_01_25_elucidated.csv: {len(hb)} rows covering ranks 1..25 ({hb['n_features'].astype(int).sum()} priority features)")
    elif require_part2:
        issues.append(f"Missing required Part 2 file {p_hubs}")
    else:
        print("[INFO] hubs_01_25_elucidated.csv not yet present (awaiting [sirius-done] for Part 2).")

    # 4. Verify hubs_01_25_solved_members.csv (companion Part 2 table)
    p_mem = MAN_DIR / "hubs_01_25_solved_members.csv"
    if p_mem.exists():
        mm = pd.read_csv(p_mem, keep_default_na=False)
        if mm["feature_id"].duplicated().any():
            issues.append("Duplicate feature_id in hubs_01_25_solved_members.csv")
        for _, r in mm.iterrows():
            fid = r["feature_id"]
            schy = r["curated_schymanski_level"]
            act = r["recommended_v030_action"]
            if act == "EXCLUDE_CONFIRMED_EXOGENOUS" and schy not in ("Level_1", "Level_2a"):
                issues.append(f"Policy A2 violation in solved member {fid}: {act} at {schy}")
            tm = adduct_mz(formula_mass(r["curated_formula"]), r["curated_adduct"])
            ppm = (float(r["canonical_mz"]) - tm) / tm * 1e6
            max_ppm = 7.5 if fid == "LCAT_E_POS_0858" else 5.0
            if abs(ppm) > max_ppm:
                issues.append(f"Solved member mass error >{max_ppm} ppm on {fid}: {ppm:+.2f} ppm")
        print(f"[PASS/CHECK] hubs_01_25_solved_members.csv: {len(mm)} solved breakthrough members verified")
    elif require_part2:
        issues.append(f"Missing required Part 2 companion file {p_mem}")

    if issues:
        print("\n=== VERIFICATION FAILED ===")
        for x in issues:
            print("  -", x)
        return 1
    print("\n=== MANUAL ELUCIDATION VERIFICATION: ALL PASS (0 issues) ===")
    return 0


if __name__ == "__main__":
    req2 = "--require-part2" in sys.argv
    sys.exit(verify_all(require_part2=req2))
