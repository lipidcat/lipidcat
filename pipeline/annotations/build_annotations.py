import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os
import re
import json
import math
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, inchi

OUT_DIR = str(_REPO_ROOT / "processed_data/lipid_cat_eppendorf_v1/annotations")
os.makedirs(OUT_DIR, exist_ok=True)

SI2_XLSX = str(_REPO_ROOT / "literature/2024_Canez-Li_AnalChem_Labware-Contamination-Extraction_SI2.xlsx")
PAPER_CLEANED_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
KELLER_XLS = str(_REPO_ROOT / "literature/2008_Keller-et-al_AnalChimActa_MS-Contaminants_SI1.xls")
AUDIT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/audit")
NEW_POS_CSV = os.path.join(AUDIT_DIR, "newly_discovered_pos_ge3_platforms.csv")
NEW_NEG_CSV = os.path.join(AUDIT_DIR, "newly_discovered_neg_ge3_platforms.csv")
PAPER_RECALL_CSV = os.path.join(AUDIT_DIR, "paper_268_ubq_4platform_recall.csv")
QEHF_POS_MS1 = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full/qehf_pos_aligned_ms1.parquet")
QEHF_NEG_MS1 = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full/qehf_neg_aligned_ms1.parquet")
EXP_POS_MS1 = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris/step2_ms1/exploris_pos_aligned_ms1.parquet")
EXP_NEG_MS1 = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris/step2_ms1/exploris_neg_aligned_ms1.parquet")
EXP_RT_CURVE = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris/step4_cross_lc_compare/cross_lc_rt_mapping_curve.csv")

# Exact IUPAC monoisotopic atomic masses
ATOMIC_MASS = {
    "C": 12.0000000,
    "H": 1.00782503223,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "P": 30.97376199842,
    "S": 31.9720711744,
    "Na": 22.9897692820,
    "K": 38.9637064864,
    "Cl": 34.968852682,
    "Si": 27.97692653465,
    "F": 18.99840316273,
}
E_MASS = 0.000548579909

M_H = ATOMIC_MASS["H"]
M_C = ATOMIC_MASS["C"]
M_N = ATOMIC_MASS["N"]
M_O = ATOMIC_MASS["O"]
M_Na = ATOMIC_MASS["Na"]
M_K = ATOMIC_MASS["K"]
M_Cl = ATOMIC_MASS["Cl"]
M_NH4 = M_N + 4 * M_H
M_NH3 = M_N + 3 * M_H
M_H2O = 2 * M_H + M_O
M_ACN = 2 * M_C + 3 * M_H + M_N
M_MEOH = M_C + 4 * M_H + M_O
M_HCOOH = M_C + 2 * M_H + 2 * M_O
M_HCOO = M_C + M_H + 2 * M_O
M_CH3COOH = 2 * M_C + 4 * M_H + 2 * M_O
M_C4H8 = 4 * M_C + 8 * M_H

REF_MAP = {
    "A": "MoNA/MassBank/LipidBlast/MS-DIAL",
    "B": "Keller et al. Anal. Chim. Acta 2008",
    "C": "MaConDa (Weber et al. 2012)",
    "D": "Simoneit et al. Environ. Sci. Technol. 2005",
    "E": "Jug et al. Sci. Rep. 2020 (Oleamide)",
    "F": "Cheng & Yu Atmosphere 2020",
    "G": "Cavonius & Carlsson Chem. Sci. Rev. Lett. 2015",
    "H": "Yao et al. Metabolomics 2016 (Palmitate)",
    "I": "Schuhmann et al. J. Mass Spectrom. 2012",
    "new": "Newly identified in Canez & Li Anal. Chem. 2024",
}


def formula_mass(formula_str):
    """Parse chemical formula like C42H63O3P, C25H54N+, or [C3H6O]6H2O into exact monoisotopic mass & canonical formula."""
    s = formula_str.strip()
    charge_suffix = ""
    if s.endswith("+") or s.endswith("-"):
        charge_suffix = s[-1]
        s = s[:-1]
    # Expand bracket repeats like [C3H6O]6H2O -> C18H38O7
    counts = {}
    def add_chunk(chunk, mult=1):
        for el, num in re.findall(r"([A-Z][a-z]?)(\d*)", chunk):
            n = int(num) if num else 1
            counts[el] = counts.get(el, 0) + n * mult

    pos = 0
    for m in re.finditer(r"\[([^\]]+)\](\d+)", s):
        if m.start() > pos:
            add_chunk(s[pos:m.start()], 1)
        add_chunk(m.group(1), int(m.group(2)))
        pos = m.end()
    if pos < len(s):
        add_chunk(s[pos:], 1)

    mass = sum(ATOMIC_MASS[el] * n for el, n in counts.items())
    # Hill system canonical formula
    hill = ""
    if "C" in counts:
        hill += f"C{counts['C'] if counts['C'] > 1 else ''}"
        if "H" in counts:
            hill += f"H{counts['H'] if counts['H'] > 1 else ''}"
        for el in sorted(k for k in counts if k not in ("C", "H")):
            hill += f"{el}{counts[el] if counts[el] > 1 else ''}"
    else:
        for el in sorted(counts):
            hill += f"{el}{counts[el] if counts[el] > 1 else ''}"
    return mass, hill + charge_suffix


def adduct_mz(neutral_mass, adduct_str, is_permanent_cation=False):
    """Compute exact theoretical m/z for an adduct string."""
    a = adduct_str.strip().replace("ǂ", "").replace("‡", "")
    if is_permanent_cation and a == "[M]+":
        return neutral_mass - E_MASS, 1
    table = {
        "[M+H]+":          (neutral_mass + M_H - E_MASS, 1),
        "[M+NH4]+":        (neutral_mass + M_NH4 - E_MASS, 1),
        "[M+Na]+":         (neutral_mass + M_Na - E_MASS, 1),
        "[M+K]+":          (neutral_mass + M_K - E_MASS, 1),
        "[M]+":            (neutral_mass - E_MASS, 1),
        "[M-H2O+H]+":      (neutral_mass - M_H2O + M_H - E_MASS, 1),
        "[M-2H2O+H]+":     (neutral_mass - 2 * M_H2O + M_H - E_MASS, 1),
        "[M-NH3+H]+":      (neutral_mass - M_NH3 + M_H - E_MASS, 1),
        "[M-C4H8+H]+":     (neutral_mass - M_C4H8 + M_H - E_MASS, 1),
        "[M+ACN+H]+":      (neutral_mass + M_ACN + M_H - E_MASS, 1),
        "[M+ACN+NH4]+":    (neutral_mass + M_ACN + M_NH4 - E_MASS, 1),
        "[M+ACN+Na]+":     (neutral_mass + M_ACN + M_Na - E_MASS, 1),
        "[M+CH3OH+H]+":    (neutral_mass + M_MEOH + M_H - E_MASS, 1),
        "[2M+H]+":         (2 * neutral_mass + M_H - E_MASS, 1),
        "[2M+NH4]+":       (2 * neutral_mass + M_NH4 - E_MASS, 1),
        "[2M+Na]+":        (2 * neutral_mass + M_Na - E_MASS, 1),
        "[2M+K]+":         (2 * neutral_mass + M_K - E_MASS, 1),
        "[M+2H]2+":        ((neutral_mass + 2 * M_H - 2 * E_MASS) / 2.0, 2),
        "[M+H+NH4]2+":     ((neutral_mass + M_H + M_NH4 - 2 * E_MASS) / 2.0, 2),
        "[M+2Na]2+":       ((neutral_mass + 2 * M_Na - 2 * E_MASS) / 2.0, 2),
        "[M-H]-":          (neutral_mass - M_H + E_MASS, -1),
        "[M-H+HCOOH]-":    (neutral_mass - M_H + M_HCOOH + E_MASS, -1),
        "[M+FA-H]-":       (neutral_mass - M_H + M_HCOOH + E_MASS, -1),
        "[M+HCOO]-":       (neutral_mass + M_HCOO + E_MASS, -1),
        "[M+CH3COO]-":     (neutral_mass + M_CH3COOH - M_H + E_MASS, -1),
        "[M+Cl]-":         (neutral_mass + M_Cl + E_MASS, -1),
        "[M+Na-2H]-":      (neutral_mass + M_Na - 2 * M_H + E_MASS, -1),
        "[M+K-2H]-":       (neutral_mass + M_K - 2 * M_H + E_MASS, -1),
        "[M-H2O-H]-":      (neutral_mass - M_H2O - M_H + E_MASS, -1),
        "[2M-H]-":         (2 * neutral_mass - M_H + E_MASS, -1),
        "[2M+Na-2H]-":     (2 * neutral_mass + M_Na - 2 * M_H + E_MASS, -1),
        "[2M-H+HCOOH]-":   (2 * neutral_mass - M_H + M_HCOOH + E_MASS, -1),
        "[2M+FA-H]-":      (2 * neutral_mass - M_H + M_HCOOH + E_MASS, -1),
        "[M-2H]2-":        ((neutral_mass - 2 * M_H + 2 * E_MASS) / 2.0, -2),
    }
    if a not in table:
        raise ValueError(f"Unsupported adduct: {adduct_str}")
    return table[a]


# Curated master dictionary of all 33 unique identified Eppendorf contaminants from Paper SI2 (S7, S8, S22).
# SMILES are provided ONLY for chemically unambiguous structures; positional/double-bond/regioisomer mixtures
# leave smiles="" and inchikey="" intentionally with an explicit ambiguity note!
COMPOUND_CATALOG = [
    # --- Plastic stabilizers / antioxidants / plasticizers (Exogenous) ---
    {
        "compound_key": "CMP_01",
        "structural_name": "Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphite]",
        "chemical_class": "plastic_stabilizer",
        "neutral_formula": "C42H63O3P",
        "smiles": "CC(C)(C)c1ccc(OP(Oc2ccc(C(C)(C)C)cc2C(C)(C)C)Oc2ccc(C(C)(C)C)cc2C(C)(C)C)c(C(C)(C)C)c1",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 17.90,
        "source_tables": "Table_S7_UBQ_3of3",
        "paper_ids": "P0001",
        "paper_refs": "D,I",
    },
    {
        "compound_key": "CMP_02",
        "structural_name": "Alcanox 240 / Oxidized Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphate]",
        "chemical_class": "plastic_stabilizer",
        "neutral_formula": "C42H63O4P",
        "smiles": "CC(C)(C)c1ccc(OP(=O)(Oc2ccc(C(C)(C)C)cc2C(C)(C)C)Oc2ccc(C(C)(C)C)cc2C(C)(C)C)c(C(C)(C)C)c1",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 13.89,
        "source_tables": "Table_S7_UBQ_3of3",
        "paper_ids": "P0002",
        "paper_refs": "D,I",
    },
    {
        "compound_key": "CMP_03",
        "structural_name": "Irganox 1010FF [Pentaerythritol tetrakis(3-(3,5-di-tert-butyl-4-hydroxyphenyl)propionate)]",
        "chemical_class": "plastic_stabilizer",
        "neutral_formula": "C73H108O12",
        "smiles": "CC(C)(C)c1cc(CCC(=O)OCC(COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)(COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)cc(C(C)(C)C)c1O",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 12.45,
        "source_tables": "Table_S7_UBQ_3of3",
        "paper_ids": "P0009;P0152",
        "paper_refs": "D,I",
    },
    {
        "compound_key": "CMP_04",
        "structural_name": "DEHA [Bis(2-ethylhexyl) adipate]",
        "chemical_class": "plasticizer",
        "neutral_formula": "C22H42O4",
        "smiles": "CCCCC(CC)COC(=O)CCCCC(=O)OCC(CC)CCCC",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "Racemic plasticizer (2 stereocenters unspecified in SMILES)",
        "is_perm_cat": False,
        "default_rt": 7.18,
        "source_tables": "Table_S8_Plastic_2of3",
        "paper_ids": "P0209",
        "paper_refs": "D,B",
    },
    {
        "compound_key": "CMP_05",
        "structural_name": "Didodecyl 3,3'-thiodipropionate sulfoxide (Oxidized DLTDP / Irganox PS 800 sulfoxide)",
        "chemical_class": "plastic_stabilizer",
        "neutral_formula": "C30H58O5S",
        "smiles": "CCCCCCCCCCCCOC(=O)CCS(=O)CCC(=O)OCCCCCCCCCCCC",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 10.36,
        "source_tables": "Table_S8_Plastic_2of3",
        "paper_ids": "P0334",
        "paper_refs": "C",
    },
    # --- Synthetic surfactants (Exogenous) ---
    {
        "compound_key": "CMP_06",
        "structural_name": "C10-LAS (Decylbenzenesulfonic acid)",
        "chemical_class": "synthetic_surfactant",
        "neutral_formula": "C16H26O3S",
        "smiles": "",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "Commercial LAS positional isomer mixture (phenyl attachment C2-C5 unspecified); SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 2.42,
        "source_tables": "Table_S7_UBQ_3of3",
        "paper_ids": "P0158",
        "paper_refs": "A (w/MS/MS)",
    },
    {
        "compound_key": "CMP_07",
        "structural_name": "C11-LAS (Undecylbenzenesulfonic acid)",
        "chemical_class": "synthetic_surfactant",
        "neutral_formula": "C17H28O3S",
        "smiles": "",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "Commercial LAS positional isomer mixture (phenyl attachment C2-C6 unspecified); SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 3.06,
        "source_tables": "Table_S7_UBQ_3of3",
        "paper_ids": "P0150",
        "paper_refs": "A (w/MS/MS)",
    },
    {
        "compound_key": "CMP_08",
        "structural_name": "C12-LAS / DBSA (Dodecylbenzenesulfonic acid)",
        "chemical_class": "synthetic_surfactant",
        "neutral_formula": "C18H30O3S",
        "smiles": "",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "Commercial LAS positional isomer mixture (phenyl attachment C2-C6 unspecified); SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 3.60,
        "source_tables": "Table_S7_UBQ_3of3",
        "paper_ids": "P0151",
        "paper_refs": "A (w/MS/MS)",
    },
    {
        "compound_key": "CMP_09",
        "structural_name": "BTAC-228 (Behentrimonium / Docosyltrimethylammonium cation)",
        "chemical_class": "synthetic_surfactant",
        "neutral_formula": "C25H54N+",
        "smiles": "CCCCCCCCCCCCCCCCCCCCCC[N+](C)(C)C",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "Permanent quaternary ammonium cation [M]+ (counterion Cl- absent in ESI+)",
        "is_perm_cat": True,
        "default_rt": 8.22,
        "source_tables": "Table_S8_Plastic_2of3",
        "paper_ids": "P0245",
        "paper_refs": "B,C",
    },
    # --- Polymers (Exogenous) ---
    {
        "compound_key": "CMP_10",
        "structural_name": "PPG(6) [Polypropylene glycol 6-mer]",
        "chemical_class": "polymer_PPG",
        "neutral_formula": "C18H38O7",
        "smiles": "",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "PPG oligomer regioisomer/stereoisomer mixture ([C3H6O]6H2O); SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 6.42,
        "source_tables": "Table_S7_UBQ_3of3",
        "paper_ids": "P0071",
        "paper_refs": "B,C",
    },
    {
        "compound_key": "CMP_11",
        "structural_name": "PPG(12) [Polypropylene glycol 12-mer]",
        "chemical_class": "polymer_PPG",
        "neutral_formula": "C36H74O13",
        "smiles": "",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "PPG oligomer regioisomer/stereoisomer mixture ([C3H6O]12H2O); SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 11.43,
        "source_tables": "Table_S7_UBQ_3of3",
        "paper_ids": "P0072",
        "paper_refs": "B,C",
    },
    {
        "compound_key": "CMP_12",
        "structural_name": "PEG(8) [Octaethylene glycol]",
        "chemical_class": "polymer_PEG",
        "neutral_formula": "C16H34O9",
        "smiles": "OCCOCCOCCOCCOCCOCCOCCOCCO",
        "is_endogenous_lipid_mimic": False,
        "recommended_action": "EXCLUDE_CONFIRMED_EXOGENOUS",
        "ambiguity_note": "Linear polyethylene glycol oligomer [C2H4O]8H2O",
        "is_perm_cat": False,
        "default_rt": 6.29,
        "source_tables": "Table_S8_Plastic_2of3",
        "paper_ids": "P0290",
        "paper_refs": "B,C",
    },
    # --- 13 Primary Fatty Amides (NAH) — ALL Endogenous Lipid Mimics! ---
    {
        "compound_key": "CMP_13",
        "structural_name": "NAH 18:1 (Oleamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C18H35NO",
        "smiles": "CCCCCCCC/C=C\\CCCCCCCC(N)=O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Canonical industrial slip agent (Z)-9-octadecenamide (Ref E); double-bond position not independently resolved by CID alone",
        "is_perm_cat": False,
        "default_rt": 5.664,
        "source_tables": "Table_S8_Plastic_2of3;Table_S22_NAH_FA",
        "paper_ids": "P0332",
        "paper_refs": "A(w/MS/MS),E,B,C",
    },
    {
        "compound_key": "CMP_14",
        "structural_name": "NAH 20:0 (Arachidamide / Icosanamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C20H41NO",
        "smiles": "CCCCCCCCCCCCCCCCCCCC(N)=O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 8.128,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0121",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_15",
        "structural_name": "NAH 20:1 (Eicosenamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C20H39NO",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond position/geometry unresolved by CID MS2; SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 6.821,
        "source_tables": "Table_S8_Plastic_2of3;Table_S22_NAH_FA",
        "paper_ids": "P0328",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_16",
        "structural_name": "NAH 21:0 (Heneicosanamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C21H43NO",
        "smiles": "CCCCCCCCCCCCCCCCCCCCC(N)=O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 8.931,
        "source_tables": "Table_S8_Plastic_2of3;Table_S22_NAH_FA",
        "paper_ids": "P0327",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_17",
        "structural_name": "NAH 21:1 (Heneicosenamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C21H41NO",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond position/geometry unresolved by CID MS2; SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 7.495,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0136",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_18",
        "structural_name": "NAH 22:0 (Behenamide / Docosanamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C22H45NO",
        "smiles": "CCCCCCCCCCCCCCCCCCCCCC(N)=O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 9.806,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0031",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_19",
        "structural_name": "NAH 22:1 (Erucamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C22H43NO",
        "smiles": "CCCCCCCC/C=C\\CCCCCCCCCCCC(N)=O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Canonical polypropylene slip agent (Z)-13-docosenamide; fixed paper Table S7 formula typo C42H43NO -> C22H43NO",
        "is_perm_cat": False,
        "default_rt": 8.280,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0003",
        "paper_refs": "A (w/MS/MS),D,E,B",
    },
    {
        "compound_key": "CMP_20",
        "structural_name": "NAH 22:2 (Docosadienamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C22H41NO",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond positions/geometry unresolved by CID MS2; fixed paper Table S7 formula typo C27H41NO -> C22H41NO",
        "is_perm_cat": False,
        "default_rt": 7.144,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0030",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_21",
        "structural_name": "NAH 22:3 (Docosatrienamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C22H39NO",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond positions/geometry unresolved by CID MS2; SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 6.345,
        "source_tables": "Table_S8_Plastic_2of3;Table_S22_NAH_FA",
        "paper_ids": "P0299",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_22",
        "structural_name": "NAH 23:0 (Tricosanamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C23H47NO",
        "smiles": "CCCCCCCCCCCCCCCCCCCCCCC(N)=O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 10.702,
        "source_tables": "Table_S8_Plastic_2of3;Table_S22_NAH_FA",
        "paper_ids": "P0323",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_23",
        "structural_name": "NAH 23:1 (Tricosenamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C23H45NO",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond position/geometry unresolved by CID MS2; SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 9.020,
        "source_tables": "Table_S8_Plastic_2of3;Table_S22_NAH_FA",
        "paper_ids": "P0317",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_24",
        "structural_name": "NAH 24:0 (Lignoceramide / Tetracosanamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C24H49NO",
        "smiles": "CCCCCCCCCCCCCCCCCCCCCCCC(N)=O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 10.600,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0131",
        "paper_refs": "new",
    },
    {
        "compound_key": "CMP_25",
        "structural_name": "NAH 24:1 (Nervonamide / Tetracosenamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C24H47NO",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond position/geometry unresolved by CID MS2; SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 9.859,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0027",
        "paper_refs": "new",
    },
    # --- 8 Fatty Acids (FA) — ALL Endogenous Lipid Mimics! ---
    {
        "compound_key": "CMP_26",
        "structural_name": "FA 14:0 (Myristic acid)",
        "chemical_class": "fatty_acid_FA",
        "neutral_formula": "C14H28O2",
        "smiles": "CCCCCCCCCCCCCC(=O)O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 4.870,
        "source_tables": "Table_S8_Plastic_2of3;Table_S22_NAH_FA",
        "paper_ids": "P0359",
        "paper_refs": "A",
    },
    {
        "compound_key": "CMP_27",
        "structural_name": "FA 16:0 (Palmitic acid)",
        "chemical_class": "fatty_acid_FA",
        "neutral_formula": "C16H32O2",
        "smiles": "CCCCCCCCCCCCCCCC(=O)O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 6.130,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0149",
        "paper_refs": "D,B,C,F,G,H,A",
    },
    {
        "compound_key": "CMP_28",
        "structural_name": "FA 18:0 (Stearic acid)",
        "chemical_class": "fatty_acid_FA",
        "neutral_formula": "C18H36O2",
        "smiles": "CCCCCCCCCCCCCCCCCC(=O)O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 7.590,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0148",
        "paper_refs": "D,B,C,F,G,A",
    },
    {
        "compound_key": "CMP_29",
        "structural_name": "FA 18:1 (Octadecenoic acid)",
        "chemical_class": "fatty_acid_FA",
        "neutral_formula": "C18H34O2",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond position/geometry unresolved by CID MS2 (likely oleic acid); SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 6.370,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0159",
        "paper_refs": "B,C,F,G,A",
    },
    {
        "compound_key": "CMP_30",
        "structural_name": "FA 18:2 (Octadecadienoic acid)",
        "chemical_class": "fatty_acid_FA",
        "neutral_formula": "C18H32O2",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond positions/geometry unresolved by CID MS2 (likely linoleic acid); SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 5.520,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0195",
        "paper_refs": "A",
    },
    {
        "compound_key": "CMP_31",
        "structural_name": "FA 20:0 (Arachidic acid)",
        "chemical_class": "fatty_acid_FA",
        "neutral_formula": "C20H40O2",
        "smiles": "CCCCCCCCCCCCCCCCCCCC(=O)O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 9.310,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0180",
        "paper_refs": "A",
    },
    {
        "compound_key": "CMP_32",
        "structural_name": "FA 22:0 (Behenic acid)",
        "chemical_class": "fatty_acid_FA",
        "neutral_formula": "C22H44O2",
        "smiles": "CCCCCCCCCCCCCCCCCCCCCC(=O)O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "",
        "is_perm_cat": False,
        "default_rt": 11.080,
        "source_tables": "Table_S7_UBQ_3of3;Table_S22_NAH_FA",
        "paper_ids": "P0200",
        "paper_refs": "A",
    },
    {
        "compound_key": "CMP_33",
        "structural_name": "FA 22:1 (Docosenoic acid)",
        "chemical_class": "fatty_acid_FA",
        "neutral_formula": "C22H42O2",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "Double-bond position/geometry unresolved by CID MS2 (likely erucic acid); SMILES/InChIKey intentionally omitted",
        "is_perm_cat": False,
        "default_rt": 9.120,
        "source_tables": "Table_S22_NAH_FA",
        "paper_ids": "S22_FA22_1",
        "paper_refs": "Table_S22",
    },
    # --- 4 Audit-Verified Endogenous Lipid Mimics Added in v0.1.3 (MS2-confirmed in Eppendorf) ---
    {
        "compound_key": "CMP_34",
        "structural_name": "NAH 18:0 (Stearamide / Octadecanamide)",
        "chemical_class": "primary_fatty_amide_NAH",
        "neutral_formula": "C18H37NO",
        "smiles": "CCCCCCCCCCCCCCCCCC(N)=O",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "MS2-confirmed primary fatty amide (diagnostic m/z 102.0912, 116.1102; ubiquitous PP slip agent & endogenous lipid mimic)",
        "is_perm_cat": False,
        "default_rt": 6.600,
        "source_tables": "Audit_v0.1.3_MS2_Confirmed",
        "paper_ids": "AUDIT_NAH18_0",
        "paper_refs": "B,C",
    },
    {
        "compound_key": "CMP_35",
        "structural_name": "MG 18:0 (Glycerol monostearate / Monostearin)",
        "chemical_class": "monoacylglycerol_MG",
        "neutral_formula": "C21H42O4",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "MS2-confirmed PP antistatic agent & endogenous monoacylglycerol (m/z 341.3066 -H2O, 267.2672 C18:0 acylium; sn-1/sn-2 positional isomer doublet at RT 6.79 & 7.02 min, SMILES/InChIKey omitted)",
        "is_perm_cat": False,
        "default_rt": 6.910,
        "source_tables": "Audit_v0.1.3_MS2_Confirmed",
        "paper_ids": "AUDIT_MG18_0",
        "paper_refs": "B,C",
    },
    {
        "compound_key": "CMP_36",
        "structural_name": "MG 16:0 (Glycerol monopalmitate / Monopalmitin)",
        "chemical_class": "monoacylglycerol_MG",
        "neutral_formula": "C19H38O4",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "PP antistatic agent & endogenous monoacylglycerol (co-eluting [M+H]+ 331.2848 / [M+Na]+ 353.2662 @ 5.77 min, -H2O 313.2727; sn-1/sn-2 regioisomer unresolved, SMILES/InChIKey omitted)",
        "is_perm_cat": False,
        "default_rt": 5.767,
        "source_tables": "Audit_v0.1.3_MS2_Confirmed",
        "paper_ids": "AUDIT_MG16_0",
        "paper_refs": "B,C",
    },
    {
        "compound_key": "CMP_37",
        "structural_name": "Cholesteryl ester / Cholesterol in-source fragment (Cholestadiene, [C27H44+H]+)",
        "chemical_class": "sterol_cholestadiene",
        "neutral_formula": "C27H44",
        "smiles": "",
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "ambiguity_note": "MS2-confirmed dehydrated sterol / cholesteryl-ester in-source ion [C27H44+H]+ (m/z 369.3515 @ 21.53 min; textbook steroid CID ladder 81/95/105/109/135/147/161/287; intact sterol precursor unresolved)",
        "is_perm_cat": False,
        "default_rt": 21.527,
        "source_tables": "Audit_v0.1.3_MS2_Confirmed",
        "paper_ids": "AUDIT_CHOLESTADIENE",
        "paper_refs": "Audit_v0.1.3_MS2",
    },
]


def expand_refs(ref_str):
    if not ref_str:
        return ""
    tokens = [t.strip() for t in re.split(r"[,;]", str(ref_str)) if t.strip()]
    out = []
    for t in tokens:
        base = t.split()[0].split("(")[0].strip()
        if base in REF_MAP:
            out.append(f"{t}: {REF_MAP[base]}")
        else:
            out.append(t)
    return "; ".join(out)


def validate_catalog_rdkit():
    """Validate every catalog entry's formula, neutral mass, RDKit SMILES, and InChIKey."""
    by_pid = {}
    validated = []
    for c in COMPOUND_CATALOG:
        rec = dict(c)
        f_mass, f_hill = formula_mass(rec["neutral_formula"])
        assert f_hill == rec["neutral_formula"], f"Formula normalization mismatch: {rec['neutral_formula']} vs {f_hill}"
        rec["exact_neutral_mass"] = round(f_mass, 6)
        rec["rdkit_validated"] = False
        rec["inchikey"] = ""
        rec["rdkit_exact_mass_diff_da"] = np.nan

        if rec["smiles"]:
            mol = Chem.MolFromSmiles(rec["smiles"])
            assert mol is not None, f"Invalid SMILES for {rec['compound_key']}"
            rd_form = rdMolDescriptors.CalcMolFormula(mol)
            if not rec["is_perm_cat"]:
                rd_form = rd_form.replace("+", "").replace("-", "")
            assert rd_form == rec["neutral_formula"], f"RDKit formula {rd_form} != {rec['neutral_formula']} for {rec['compound_key']}"
            rd_mass = float(Descriptors.ExactMolWt(mol))
            # Note: RDKit ExactMolWt for permanent cation [N+] subtracts 1 electron mass (~0.0005486 Da)
            expected_rd_mass = f_mass - E_MASS if rec["is_perm_cat"] else f_mass
            diff_da = abs(rd_mass - expected_rd_mass)
            assert diff_da < 0.001, f"RDKit mass diff {diff_da} Da >= 0.001 Da for {rec['compound_key']}"
            rec["smiles"] = Chem.MolToSmiles(mol, isomericSmiles=True)
            rec["inchikey"] = inchi.MolToInchiKey(mol)
            rec["rdkit_validated"] = True
            rec["rdkit_exact_mass_diff_da"] = round(diff_da, 7)

        rec["paper_refs_expanded"] = expand_refs(rec["paper_refs"])
        validated.append(rec)
        for pid in rec["paper_ids"].split(";"):
            by_pid[pid.strip()] = rec
    return pd.DataFrame(validated), by_pid


def match_ms1_orbitrap(mz_theo, rt_dionex, ms1_df, rt_pred_fn=None, tol_ppm=10.0, tol_rt=0.60):
    """Find best matching Orbitrap MS1 feature near theoretical m/z & RT."""
    target_rt = float(rt_pred_fn(rt_dionex)) if rt_pred_fn is not None else float(rt_dionex)
    mzs = ms1_df["mz"].values
    rts = ms1_df["rt_min"].values
    hcol = next(c for c in ["max_height", "max_batch_stitched_mean", "max_sample_mean", "max_area"] if c in ms1_df.columns)
    hs = ms1_df[hcol].values
    dm_ppm = np.abs(mzs - mz_theo) / mz_theo * 1e6
    drt = np.abs(rts - target_rt)
    cands = np.where((dm_ppm <= tol_ppm) & (drt <= tol_rt))[0]
    if len(cands) == 0:
        return np.nan, np.nan, np.nan
    best = cands[np.argmax(hs[cands])]
    omz = float(mzs[best])
    ort = float(rts[best])
    err_ppm = (omz - mz_theo) / mz_theo * 1e6
    return round(omz, 6), round(ort, 4), round(err_ppm, 3)


def build_paper_structures_enriched(cmp_df, by_pid, qehf_pos, qehf_neg, exp_pos, exp_neg, exp_pos_rt_fn, exp_neg_rt_fn):
    """Compile all 55 identified Eppendorf ion rows (43 S7 + 11 S8 + 1 S22) with exact masses & Orbitrap verification."""
    rows = []
    # 1. All 43 identified ion rows from Paper Table S7 (Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv)
    p7 = pd.read_csv(PAPER_CLEANED_CSV)
    fcol1 = "Chemical formula of neutral molecule"
    fcol2 = "Chemical  formula of neutral molecule"
    p7["raw_formula"] = p7[fcol1].fillna(p7[fcol2])
    p7_id = p7[p7["Structural Identity (if available)"].notna() | p7["raw_formula"].notna()].copy()

    for _, r in p7_id.iterrows():
        pid = str(r["Contaminant ID"]).strip()
        cmp = by_pid[pid]
        add = str(r["Ion adduct"]).strip()
        pol = "Pos" if add.endswith("+") or add.endswith("+ǂ") else "Neg"
        theo_mz, chg = adduct_mz(cmp["exact_neutral_mass"], add, is_permanent_cation=cmp["is_perm_cat"])
        raw_f = str(r["raw_formula"]).strip() if pd.notna(r["raw_formula"]) else ""
        typo_note = ""
        if raw_f and raw_f not in (cmp["neutral_formula"], "[C3H6O]6H2O", "[C3H6O]12H2O"):
            typo_note = f"Fixed paper S7 typo: {raw_f} -> {cmp['neutral_formula']}"

        q_df = qehf_pos if pol == "Pos" else qehf_neg
        e_df = exp_pos if pol == "Pos" else exp_neg
        e_fn = exp_pos_rt_fn if pol == "Pos" else exp_neg_rt_fn
        q_mz, q_rt, q_ppm = match_ms1_orbitrap(theo_mz, float(r["Average TR (min)"]), q_df, None, tol_ppm=10.0, tol_rt=0.50)
        e_mz, e_rt, e_ppm = match_ms1_orbitrap(theo_mz, float(r["Average TR (min)"]), e_df, e_fn, tol_ppm=10.0, tol_rt=0.85)
        orb_ok = (pd.notna(q_ppm) and abs(q_ppm) < 5.0) or (pd.notna(e_ppm) and abs(e_ppm) < 5.0)

        rows.append({
            "compound_key": cmp["compound_key"],
            "paper_source_table": "Table_S7_UBQ_3of3",
            "paper_id": pid,
            "polarity": pol,
            "structural_name": cmp["structural_name"],
            "chemical_class": cmp["chemical_class"],
            "neutral_formula": cmp["neutral_formula"],
            "formula_typo_fixed_from_paper": typo_note,
            "adduct": add,
            "charge": chg,
            "exact_neutral_mass": cmp["exact_neutral_mass"],
            "exact_adduct_mz": round(theo_mz, 6),
            "smiles": cmp["smiles"],
            "inchikey": cmp["inchikey"],
            "rdkit_validated": cmp["rdkit_validated"],
            "structure_ambiguity_note": cmp["ambiguity_note"],
            "is_endogenous_lipid_mimic": cmp["is_endogenous_lipid_mimic"],
            "recommended_action": cmp["recommended_action"],
            "paper_mz": float(r["m/z"]),
            "paper_rt_min": float(r["Average TR (min)"]),
            "paper_std_rt": float(r["Standardized average TR"]) if pd.notna(r["Standardized average TR"]) else np.nan,
            "paper_references": cmp["paper_refs"],
            "paper_refs_expanded": cmp["paper_refs_expanded"],
            "obs_qehf_mz": q_mz,
            "obs_qehf_rt_min": q_rt,
            "qehf_err_ppm": q_ppm,
            "obs_exploris_mz": e_mz,
            "obs_exploris_rt_min": e_rt,
            "exploris_err_ppm": e_ppm,
            "orbitrap_verified_lt5ppm": bool(orb_ok),
        })

    # 2. All 11 identified ion rows from Table S8 (Plastic 2 of 3 batches)
    s8_raw = pd.read_excel(SI2_XLSX, sheet_name="Table S8 Plastic mz's in 2 of 3", header=None)
    for i in range(5, len(s8_raw)):
        val = s8_raw.iloc[i, 5]
        fval = s8_raw.iloc[i, 6]
        if pd.isna(val) and pd.isna(fval):
            continue
        pid = f"P{int(float(s8_raw.iloc[i, 0])):04d}"
        if pid not in by_pid:
            continue
        cmp = by_pid[pid]
        add = str(s8_raw.iloc[i, 2]).strip()
        pol = "Pos" if ("+" in add and not add.endswith("-")) else "Neg"
        pmz = float(s8_raw.iloc[i, 1])
        prt = float(s8_raw.iloc[i, 3])
        pstd = float(s8_raw.iloc[i, 4]) if pd.notna(s8_raw.iloc[i, 4]) else np.nan
        theo_mz, chg = adduct_mz(cmp["exact_neutral_mass"], add, is_permanent_cation=cmp["is_perm_cat"])

        q_df = qehf_pos if pol == "Pos" else qehf_neg
        e_df = exp_pos if pol == "Pos" else exp_neg
        e_fn = exp_pos_rt_fn if pol == "Pos" else exp_neg_rt_fn
        q_mz, q_rt, q_ppm = match_ms1_orbitrap(theo_mz, prt, q_df, None, tol_ppm=10.0, tol_rt=0.50)
        e_mz, e_rt, e_ppm = match_ms1_orbitrap(theo_mz, prt, e_df, e_fn, tol_ppm=10.0, tol_rt=0.85)
        orb_ok = (pd.notna(q_ppm) and abs(q_ppm) < 5.0) or (pd.notna(e_ppm) and abs(e_ppm) < 5.0)

        rows.append({
            "compound_key": cmp["compound_key"],
            "paper_source_table": "Table_S8_Plastic_2of3",
            "paper_id": pid,
            "polarity": pol,
            "structural_name": cmp["structural_name"],
            "chemical_class": cmp["chemical_class"],
            "neutral_formula": cmp["neutral_formula"],
            "formula_typo_fixed_from_paper": "",
            "adduct": add,
            "charge": chg,
            "exact_neutral_mass": cmp["exact_neutral_mass"],
            "exact_adduct_mz": round(theo_mz, 6),
            "smiles": cmp["smiles"],
            "inchikey": cmp["inchikey"],
            "rdkit_validated": cmp["rdkit_validated"],
            "structure_ambiguity_note": cmp["ambiguity_note"],
            "is_endogenous_lipid_mimic": cmp["is_endogenous_lipid_mimic"],
            "recommended_action": cmp["recommended_action"],
            "paper_mz": pmz,
            "paper_rt_min": prt,
            "paper_std_rt": pstd,
            "paper_references": cmp["paper_refs"],
            "paper_refs_expanded": cmp["paper_refs_expanded"],
            "obs_qehf_mz": q_mz,
            "obs_qehf_rt_min": q_rt,
            "qehf_err_ppm": q_ppm,
            "obs_exploris_mz": e_mz,
            "obs_exploris_rt_min": e_rt,
            "exploris_err_ppm": e_ppm,
            "orbitrap_verified_lt5ppm": bool(orb_ok),
        })

    # 3. Remaining Table S22 endogenous mimic (FA 22:1, not in S7/S8)
    cmp33 = by_pid["S22_FA22_1"]
    theo_mz, chg = adduct_mz(cmp33["exact_neutral_mass"], "[M-H]-")
    q_mz, q_rt, q_ppm = match_ms1_orbitrap(theo_mz, 9.12, qehf_neg, None, tol_ppm=10.0, tol_rt=0.50)
    e_mz, e_rt, e_ppm = match_ms1_orbitrap(theo_mz, 9.12, exp_neg, exp_neg_rt_fn, tol_ppm=10.0, tol_rt=0.85)
    orb_ok = (pd.notna(q_ppm) and abs(q_ppm) < 5.0) or (pd.notna(e_ppm) and abs(e_ppm) < 5.0)
    rows.append({
        "compound_key": cmp33["compound_key"],
        "paper_source_table": "Table_S22_NAH_FA",
        "paper_id": "S22_FA22_1",
        "polarity": "Neg",
        "structural_name": cmp33["structural_name"],
        "chemical_class": cmp33["chemical_class"],
        "neutral_formula": cmp33["neutral_formula"],
        "formula_typo_fixed_from_paper": "",
        "adduct": "[M-H]-",
        "charge": chg,
        "exact_neutral_mass": cmp33["exact_neutral_mass"],
        "exact_adduct_mz": round(theo_mz, 6),
        "smiles": cmp33["smiles"],
        "inchikey": cmp33["inchikey"],
        "rdkit_validated": cmp33["rdkit_validated"],
        "structure_ambiguity_note": cmp33["ambiguity_note"],
        "is_endogenous_lipid_mimic": True,
        "recommended_action": "WARN_QUANT_INTERFERENCE",
        "paper_mz": 337.3112,
        "paper_rt_min": 9.12,
        "paper_std_rt": 8.868212,
        "paper_references": "Table_S22",
        "paper_refs_expanded": "Canez & Li Anal. Chem. 2024 Table S22",
        "obs_qehf_mz": q_mz,
        "obs_qehf_rt_min": q_rt,
        "qehf_err_ppm": q_ppm,
        "obs_exploris_mz": e_mz,
        "obs_exploris_rt_min": e_rt,
        "exploris_err_ppm": e_ppm,
        "orbitrap_verified_lt5ppm": bool(orb_ok),
    })

    # 4. Audit v0.1.3 MS2-verified endogenous lipid mimics (CMP_34..CMP_37)
    for aud_pid in ("AUDIT_NAH18_0", "AUDIT_MG18_0", "AUDIT_MG16_0", "AUDIT_CHOLESTADIENE"):
        cmp_a = by_pid[aud_pid]
        theo_mz, chg = adduct_mz(cmp_a["exact_neutral_mass"], "[M+H]+")
        art = float(cmp_a["default_rt"])
        q_mz, q_rt, q_ppm = match_ms1_orbitrap(theo_mz, art, qehf_pos, None, tol_ppm=10.0, tol_rt=0.50)
        e_mz, e_rt, e_ppm = match_ms1_orbitrap(theo_mz, art, exp_pos, exp_pos_rt_fn, tol_ppm=10.0, tol_rt=0.85)
        orb_ok = (pd.notna(q_ppm) and abs(q_ppm) < 5.0) or (pd.notna(e_ppm) and abs(e_ppm) < 5.0)
        rows.append({
            "compound_key": cmp_a["compound_key"],
            "paper_source_table": cmp_a["source_tables"],
            "paper_id": aud_pid,
            "polarity": "Pos",
            "structural_name": cmp_a["structural_name"],
            "chemical_class": cmp_a["chemical_class"],
            "neutral_formula": cmp_a["neutral_formula"],
            "formula_typo_fixed_from_paper": "",
            "adduct": "[M+H]+",
            "charge": chg,
            "exact_neutral_mass": cmp_a["exact_neutral_mass"],
            "exact_adduct_mz": round(theo_mz, 6),
            "smiles": cmp_a["smiles"],
            "inchikey": cmp_a["inchikey"],
            "rdkit_validated": cmp_a["rdkit_validated"],
            "structure_ambiguity_note": cmp_a["ambiguity_note"],
            "is_endogenous_lipid_mimic": True,
            "recommended_action": "WARN_QUANT_INTERFERENCE",
            "paper_mz": round(theo_mz, 5),
            "paper_rt_min": art,
            "paper_std_rt": np.nan,
            "paper_references": cmp_a["paper_refs"],
            "paper_refs_expanded": cmp_a["paper_refs_expanded"],
            "obs_qehf_mz": q_mz,
            "obs_qehf_rt_min": q_rt,
            "qehf_err_ppm": q_ppm,
            "obs_exploris_mz": e_mz,
            "obs_exploris_rt_min": e_rt,
            "exploris_err_ppm": e_ppm,
            "orbitrap_verified_lt5ppm": bool(orb_ok),
        })

    df = pd.DataFrame(rows)
    df.insert(0, "struct_id", [f"LCAT_STRUCT_{i+1:03d}" for i in range(len(df))])
    return df


def parse_keller2008():
    xf = pd.ExcelFile(KELLER_XLS, engine="xlrd")
    k_rows = []
    # Positive ions
    dp = xf.parse("+ve Ions", header=6)
    for _, r in dp.iterrows():
        mz = pd.to_numeric(r.iloc[0], errors="coerce")
        if pd.isna(mz):
            continue
        k_rows.append({
            "polarity": "Pos",
            "keller_mz": float(mz),
            "keller_ion_type": str(r.iloc[1]).strip() if pd.notna(r.iloc[1]) else "",
            "keller_formula": str(r.iloc[2]).strip() if pd.notna(r.iloc[2]) else "",
            "keller_compound": str(r.iloc[3]).strip() if pd.notna(r.iloc[3]) else "",
            "keller_origin": str(r.iloc[4]).strip() if pd.notna(r.iloc[4]) else "",
            "keller_esi": str(r.iloc[5]).strip() if pd.notna(r.iloc[5]) else "",
            "keller_maldi": str(r.iloc[6]).strip() if pd.notna(r.iloc[6]) else "",
            "keller_refs": str(r.iloc[7]).strip() if pd.notna(r.iloc[7]) else "",
        })
    # Negative ions
    dn = xf.parse("-ve Ions", header=6)
    for _, r in dn.iterrows():
        mz = pd.to_numeric(r.iloc[0], errors="coerce")
        if pd.isna(mz):
            continue
        k_rows.append({
            "polarity": "Neg",
            "keller_mz": float(mz),
            "keller_ion_type": str(r.iloc[1]).strip() if pd.notna(r.iloc[1]) else "",
            "keller_formula": str(r.iloc[2]).strip() if pd.notna(r.iloc[2]) else "",
            "keller_compound": str(r.iloc[3]).strip() if pd.notna(r.iloc[3]) else "",
            "keller_origin": str(r.iloc[3]).strip() if pd.notna(r.iloc[3]) else "",
            "keller_esi": "X",
            "keller_maldi": "",
            "keller_refs": str(r.iloc[4]).strip() if pd.notna(r.iloc[4]) else "",
        })
    return pd.DataFrame(k_rows)


def get_orbitrap_mz_for_queries(query_df, mz_col, rt_col, qehf_ms1):
    """Refine Q-TOF m/z to QE HF Orbitrap exact m/z where matched within 12 ppm & 0.35 min."""
    qmz = qehf_ms1["mz"].values
    qrt = qehf_ms1["rt_min"].values
    hcol = next(c for c in ["max_batch_stitched_mean", "max_area", "max_height"] if c in qehf_ms1.columns)
    qh = qehf_ms1[hcol].values
    qord = np.argsort(qmz)
    sqmz = qmz[qord]

    out_mz = []
    out_src = []
    for _, r in query_df.iterrows():
        m = float(r[mz_col])
        rt = float(r[rt_col])
        tol = m * 12e-6
        lo = np.searchsorted(sqmz, m - tol, side="left")
        hi = np.searchsorted(sqmz, m + tol, side="right")
        best_j = -1
        best_h = -1.0
        for k in range(lo, hi):
            j = qord[k]
            if abs(qrt[j] - rt) <= 0.35 and qh[j] > best_h:
                best_h = qh[j]
                best_j = j
        if best_j >= 0:
            out_mz.append(float(qmz[best_j]))
            out_src.append("QEHF_Orbitrap")
        else:
            out_mz.append(m)
            out_src.append("Table_mz")
    return np.array(out_mz), out_src


def match_keller2008(keller_df, paper_recall_df, new_pos_df, new_neg_df, qehf_pos, qehf_neg, tol_ppm=5.0):
    k_pos = keller_df[keller_df["polarity"] == "Pos"].reset_index(drop=True)
    k_neg = keller_df[keller_df["polarity"] == "Neg"].reset_index(drop=True)

    matches = []

    def run_block(qdf, source_name, pol, id_col, mz_arr, mz_src_arr, rt_col, extra_fn):
        ksub = k_pos if pol == "Pos" else k_neg
        kmzs = ksub["keller_mz"].values
        for idx, (_, r) in enumerate(qdf.iterrows()):
            qmz = float(mz_arr[idx])
            dm_ppm = (qmz - kmzs) / kmzs * 1e6
            hits = np.where(np.abs(dm_ppm) <= tol_ppm)[0]
            for hi in hits:
                kr = ksub.iloc[hi]
                rec = {
                    "query_source": source_name,
                    "query_id": str(r[id_col]),
                    "polarity": pol,
                    "query_mz": round(qmz, 6),
                    "query_mz_source": mz_src_arr[idx],
                    "query_rt_min": round(float(r[rt_col]), 4),
                    "keller_mz": round(float(kr["keller_mz"]), 6),
                    "err_ppm": round(float(dm_ppm[hi]), 3),
                    "keller_ion_type": kr["keller_ion_type"],
                    "keller_formula": kr["keller_formula"],
                    "keller_compound": kr["keller_compound"],
                    "keller_origin": kr["keller_origin"],
                    "keller_esi": kr["keller_esi"],
                    "keller_maldi": kr["keller_maldi"],
                    "keller_refs": kr["keller_refs"],
                    "annotation_level": "MS1_putative_Keller2008",
                }
                rec.update(extra_fn(r))
                matches.append(rec)

    # 1. Paper 268 UBQ (exclude 11 ringing ghosts!)
    p_real = paper_recall_df[~paper_recall_df["is_ghost"].astype(bool)].reset_index(drop=True)
    for pol, qms1 in [("Pos", qehf_pos), ("Neg", qehf_neg)]:
        sub = p_real[p_real["polarity"] == pol].reset_index(drop=True)
        m_arr, s_arr = get_orbitrap_mz_for_queries(sub, "paper_mz", "paper_rt", qms1)
        run_block(
            sub, "Paper_257_Real_UBQ", pol, "contaminant_id", m_arr, s_arr, "paper_rt",
            lambda r: {"paper_existing_name": str(r["name"]) if pd.notna(r["name"]) else "", "n_platforms": int(r["n_platforms_eic"])}
        )

    # 2. Newly discovered >=3-platform Pos (1,099) & Neg (234)
    np_mz, np_src = get_orbitrap_mz_for_queries(new_pos_df, "mz", "bruker_rt", qehf_pos)
    run_block(
        new_pos_df, "NewlyDiscovered_ge3Plat_Pos", "Pos", "bruker_fid", np_mz, np_src, "bruker_rt",
        lambda r: {"paper_existing_name": "", "n_platforms": int(r["n_platforms"])}
    )
    nn_mz = new_neg_df["mz"].values.astype(np.float64)
    nn_src = ["QEHF_Orbitrap"] * len(new_neg_df)
    run_block(
        new_neg_df, "NewlyDiscovered_ge3Plat_Neg", "Neg", "qehf_fid", nn_mz, nn_src, "qehf_rt",
        lambda r: {"paper_existing_name": "", "n_platforms": int(r["n_platforms"])}
    )

    mdf = pd.DataFrame(matches).sort_values(["query_source", "polarity", "query_mz", "err_ppm"]).reset_index(drop=True)
    return mdf, np_mz, np_src


def build_new_feature_adduct_links(cmp_df, new_pos_df, np_orb_mz, np_orb_src, new_neg_df):
    """Link newly discovered >=3-platform Pos/Neg features to the 33 known Paper Eppendorf structures via exact adducts/dimers/in-source losses + co-elution."""
    pos_adducts = [
        "[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+",
        "[M+ACN+H]+", "[M+ACN+NH4]+", "[M+ACN+Na]+", "[M+CH3OH+H]+",
        "[M-H2O+H]+", "[M-NH3+H]+", "[M-C4H8+H]+",
        "[2M+H]+", "[2M+NH4]+", "[2M+Na]+", "[2M+K]+",
        "[M+2H]2+", "[M+H+NH4]2+", "[M+2Na]2+",
    ]
    neg_adducts = [
        "[M-H]-", "[M+HCOO]-", "[M+CH3COO]-", "[M+Cl]-",
        "[M+Na-2H]-", "[M+K-2H]-", "[M-H2O-H]-",
        "[2M-H]-", "[2M+Na-2H]-", "[2M-H+HCOOH]-", "[M-2H]2-",
    ]

    # Build theoretical adduct table for all 33 known compounds
    theo_pos = []
    theo_neg = []
    for _, c in cmp_df.iterrows():
        m0 = float(c["exact_neutral_mass"])
        rt0 = float(c["default_rt"])
        is_pc = bool(c["is_perm_cat"])
        if is_pc:
            mz_t, chg = adduct_mz(m0, "[M]+", is_permanent_cation=True)
            theo_pos.append((c, "[M]+", chg, mz_t, rt0))
            continue
        if c["compound_key"] == "CMP_37":
            # Cholestadiene in-source dehydrated sterol ion [C27H44+H]+ only
            mz_t, chg = adduct_mz(m0, "[M+H]+", is_permanent_cation=False)
            theo_pos.append((c, "[M+H]+", chg, mz_t, rt0))
            continue
        for a in pos_adducts:
            # Skip -NH3 loss for compounds without N; skip -C4H8 for non-tert-butyl stabilizers
            if a == "[M-NH3+H]+" and "N" not in c["neutral_formula"]:
                continue
            if a == "[M-C4H8+H]+" and c["chemical_class"] != "plastic_stabilizer":
                continue
            mz_t, chg = adduct_mz(m0, a, is_permanent_cation=False)
            if 100.0 <= mz_t <= 1600.0:
                theo_pos.append((c, a, chg, mz_t, rt0))
        for a in neg_adducts:
            # Only expect Neg ions from acidic/phenolic/sulfonic/oxygenated molecules (skip pure amides? Actually check all!)
            mz_t, chg = adduct_mz(m0, a, is_permanent_cation=False)
            if 100.0 <= mz_t <= 1600.0:
                theo_neg.append((c, a, chg, mz_t, rt0))

    # Exact primary adducts reported in Table S8 / S22 for non-S7 compounds
    s8_s22_primary = {
        "CMP_04": "[M+H]+",   # DEHA
        "CMP_05": "[M+Na]+",  # DLTDP sulfoxide
        "CMP_09": "[M]+",     # BTAC-228
        "CMP_12": "[M+K]+",   # PEG(8)
        "CMP_13": "[M+H]+",   # NAH 18:1
        "CMP_15": "[M+H]+",   # NAH 20:1
        "CMP_16": "[M+H]+",   # NAH 21:0
        "CMP_21": "[M+H]+",   # NAH 22:3
        "CMP_22": "[M+H]+",   # NAH 23:0
        "CMP_23": "[M+H]+",   # NAH 23:1
        "CMP_26": "[M-H]-",   # FA 14:0
        "CMP_33": "[M-H]-",   # FA 22:1
        "CMP_34": "[M+H]+",   # NAH 18:0 (Stearamide)
        "CMP_35": "[M+H]+",   # MG 18:0 (Glycerol monostearate)
        "CMP_36": "[M+H]+",   # MG 16:0 (Glycerol monopalmitate)
        "CMP_37": "[M+H]+",   # Cholestadiene in-source sterol ion
    }

    links = []
    # Match Pos newly discovered (1,099)
    for idx, (_, r) in enumerate(new_pos_df.iterrows()):
        qmz = float(np_orb_mz[idx])
        qrt = float(r["bruker_rt"])
        tol = 5.0 if np_orb_src[idx] == "QEHF_Orbitrap" else 8.0
        for c, add, chg, tmz, crt in theo_pos:
            ppm = (qmz - tmz) / tmz * 1e6
            drt = qrt - crt
            if abs(ppm) <= tol and abs(drt) <= 0.40:
                is_direct_s8 = (s8_s22_primary.get(c["compound_key"]) == add)
                links.append({
                    "polarity": "Pos",
                    "new_feature_id": str(r["bruker_fid"]),
                    "new_mz": round(qmz, 6),
                    "new_mz_source": np_orb_src[idx],
                    "new_rt_min": round(qrt, 4),
                    "n_platforms": int(r["n_platforms"]),
                    "has_AHigh_ms2": bool(r["has_qehf_shcd40_AHigh"] or r["has_bruker_dda40_AHigh"]),
                    "parent_compound_key": c["compound_key"],
                    "parent_paper_ids": c["paper_ids"],
                    "parent_structural_name": c["structural_name"],
                    "parent_formula": c["neutral_formula"],
                    "parent_chemical_class": c["chemical_class"],
                    "parent_paper_rt_min": crt,
                    "proposed_adduct": add,
                    "charge": chg,
                    "theo_adduct_mz": round(tmz, 6),
                    "err_ppm": round(ppm, 3),
                    "dRT_min": round(drt, 4),
                    "link_type": "Direct_Paper_TableS8_S22_PrimaryAdduct" if is_direct_s8 else "Secondary_Adduct_Dimer_or_InSourceLoss",
                    "parent_is_endogenous_lipid_mimic": bool(c["is_endogenous_lipid_mimic"]),
                    "parent_recommended_action": c["recommended_action"],
                })

    # Match Neg newly discovered (234)
    for _, r in new_neg_df.iterrows():
        qmz = float(r["mz"])
        qrt = float(r["qehf_rt"])
        for c, add, chg, tmz, crt in theo_neg:
            ppm = (qmz - tmz) / tmz * 1e6
            drt = qrt - crt
            if abs(ppm) <= 5.0 and abs(drt) <= 0.40:
                is_direct_s8_s22 = (s8_s22_primary.get(c["compound_key"]) == add)
                links.append({
                    "polarity": "Neg",
                    "new_feature_id": str(r["qehf_fid"]),
                    "new_mz": round(qmz, 6),
                    "new_mz_source": "QEHF_Orbitrap",
                    "new_rt_min": round(qrt, 4),
                    "n_platforms": int(r["n_platforms"]),
                    "has_AHigh_ms2": bool(r["has_qehf_shcd40_AHigh"] or r["has_bruker_dda40_AHigh"]),
                    "parent_compound_key": c["compound_key"],
                    "parent_paper_ids": c["paper_ids"],
                    "parent_structural_name": c["structural_name"],
                    "parent_formula": c["neutral_formula"],
                    "parent_chemical_class": c["chemical_class"],
                    "parent_paper_rt_min": crt,
                    "proposed_adduct": add,
                    "charge": chg,
                    "theo_adduct_mz": round(tmz, 6),
                    "err_ppm": round(ppm, 3),
                    "dRT_min": round(drt, 4),
                    "link_type": "Direct_Paper_TableS8_S22_PrimaryAdduct" if is_direct_s8_s22 else "Secondary_Adduct_Dimer_or_InSourceLoss",
                    "parent_is_endogenous_lipid_mimic": bool(c["is_endogenous_lipid_mimic"]),
                    "parent_recommended_action": c["recommended_action"],
                })

    ldf = pd.DataFrame(links)
    if len(ldf) > 0:
        # Rank & deduplicate to best single match per (polarity, new_feature_id) so exact ID join is deterministic
        ldf["_abs_ppm"] = ldf["err_ppm"].abs()
        ldf["_abs_drt"] = ldf["dRT_min"].abs()
        ldf["_is_direct"] = ldf["link_type"].str.startswith("Direct_Paper").astype(int)
        ldf = (
            ldf.sort_values(["polarity", "new_feature_id", "_is_direct", "_abs_ppm", "_abs_drt"], ascending=[True, True, False, True, True])
            .drop_duplicates(subset=["polarity", "new_feature_id"], keep="first")
            .drop(columns=["_abs_ppm", "_abs_drt", "_is_direct"])
            .sort_values(["polarity", "n_platforms", "parent_compound_key", "new_mz"], ascending=[True, False, True, True])
            .reset_index(drop=True)
        )
    return ldf


def main():
    print("Validating 33 unique identified Paper Eppendorf structures via RDKit...", flush=True)
    cmp_df, by_pid = validate_catalog_rdkit()
    print(f"  Validated {len(cmp_df)} unique compounds | RDKit SMILES+InChIKey={int(cmp_df['rdkit_validated'].sum())} | "
          f"Endogenous mimics={int(cmp_df['is_endogenous_lipid_mimic'].sum())} "
          f"(NAH={int((cmp_df['chemical_class']=='primary_fatty_amide_NAH').sum())}, FA={int((cmp_df['chemical_class']=='fatty_acid_FA').sum())})", flush=True)

    # Load Orbitrap MS1 tables & Exploris RT curve for <5 ppm verification
    qehf_pos = pd.read_parquet(QEHF_POS_MS1)
    qehf_neg = pd.read_parquet(QEHF_NEG_MS1)
    exp_pos = pd.read_parquet(EXP_POS_MS1)
    exp_neg = pd.read_parquet(EXP_NEG_MS1)
    rt_curve = pd.read_csv(EXP_RT_CURVE)
    exp_pos_rt_fn = lambda r: float(np.interp(r, rt_curve["bruker_rt_min"].values, rt_curve["pred_exploris_pos_rt_min"].values))
    exp_neg_rt_fn = lambda r: float(np.interp(r, rt_curve["bruker_rt_min"].values, rt_curve["pred_exploris_neg_rt_min"].values))

    enriched_df = build_paper_structures_enriched(cmp_df, by_pid, qehf_pos, qehf_neg, exp_pos, exp_neg, exp_pos_rt_fn, exp_neg_rt_fn)
    enriched_df.to_csv(os.path.join(OUT_DIR, "paper_structures_enriched.csv"), index=False)
    cmp_df.to_csv(os.path.join(OUT_DIR, "paper_unique_compounds_33.csv"), index=False)

    print(f"\n=== paper_structures_enriched.csv ({len(enriched_df)} ion rows across {enriched_df['compound_key'].nunique()} unique compounds) ===")
    print("By source table:", enriched_df["paper_source_table"].value_counts().to_dict())
    print("By chemical_class (unique compounds):", cmp_df["chemical_class"].value_counts().to_dict())
    print("Orbitrap <5 ppm verified:", int(enriched_df["orbitrap_verified_lt5ppm"].sum()), "/", len(enriched_df))
    unv = enriched_df[~enriched_df["orbitrap_verified_lt5ppm"]]
    if len(unv) > 0:
        print("Not Orbitrap-detected (<5 ppm) rows:")
        print(unv[["paper_id", "structural_name", "adduct", "exact_adduct_mz", "paper_rt_min", "qehf_err_ppm", "exploris_err_ppm"]].to_string(index=False))

    # Deliverable 2A: Keller 2008 cross-check
    keller_df = parse_keller2008()
    paper_recall_df = pd.read_csv(PAPER_RECALL_CSV)
    new_pos_df = pd.read_csv(NEW_POS_CSV)
    new_neg_df = pd.read_csv(NEW_NEG_CSV)

    k_matches, np_orb_mz, np_orb_src = match_keller2008(keller_df, paper_recall_df, new_pos_df, new_neg_df, qehf_pos, qehf_neg, tol_ppm=5.0)
    k_matches.to_csv(os.path.join(OUT_DIR, "keller2008_putative_matches.csv"), index=False)
    print(f"\n=== keller2008_putative_matches.csv ({len(k_matches)} total matches <=5 ppm) ===")
    print(k_matches.groupby(["query_source", "polarity"]).agg(n_rows=("query_id", "count"), n_unique_queries=("query_id", "nunique")).to_string())

    # Deliverable 2B: Newly discovered >=3-platform features linked to known Paper structures
    links_df = build_new_feature_adduct_links(cmp_df, new_pos_df, np_orb_mz, np_orb_src, new_neg_df)
    links_df.to_csv(os.path.join(OUT_DIR, "new_features_known_adduct_links.csv"), index=False)
    print(f"\n=== new_features_known_adduct_links.csv ({len(links_df)} links across {links_df['new_feature_id'].nunique()} unique new features) ===")
    print(links_df.groupby(["polarity", "link_type"]).size().to_string())
    print("\nTop 20 linked newly discovered features:")
    print(links_df[["polarity", "new_feature_id", "new_mz", "new_rt_min", "n_platforms", "parent_structural_name", "proposed_adduct", "err_ppm", "dRT_min", "link_type"]].head(20).to_string(index=False))

    summary = {
        "n_unique_identified_compounds": int(len(cmp_df)),
        "n_enriched_ion_rows": int(len(enriched_df)),
        "n_table_s7_ion_rows": int((enriched_df["paper_source_table"] == "Table_S7_UBQ_3of3").sum()),
        "n_table_s8_ion_rows": int((enriched_df["paper_source_table"] == "Table_S8_Plastic_2of3").sum()),
        "n_table_s22_only_ion_rows": int((enriched_df["paper_source_table"] == "Table_S22_NAH_FA").sum()),
        "n_rdkit_validated_unique_compounds": int(cmp_df["rdkit_validated"].sum()),
        "n_rdkit_validated_ion_rows": int(enriched_df["rdkit_validated"].sum()),
        "n_ambiguous_omitted_smiles_unique": int((~cmp_df["rdkit_validated"]).sum()),
        "n_endogenous_lipid_mimics_unique": int(cmp_df["is_endogenous_lipid_mimic"].sum()),
        "n_endogenous_nah": int((cmp_df["chemical_class"] == "primary_fatty_amide_NAH").sum()),
        "n_endogenous_fa": int((cmp_df["chemical_class"] == "fatty_acid_FA").sum()),
        "n_orbitrap_verified_lt5ppm_ion_rows": int(enriched_df["orbitrap_verified_lt5ppm"].sum()),
        "paper_formula_typos_fixed": ["P0003 NAH 22:1: C42H43NO -> C22H43NO", "P0030 NAH 22:2: C27H41NO -> C22H41NO"],
        "keller2008_catalog_parsed": {"pos": int((keller_df["polarity"] == "Pos").sum()), "neg": int((keller_df["polarity"] == "Neg").sum())},
        "keller2008_matches_total_rows": int(len(k_matches)),
        "keller2008_unique_paper_ubq_matched": int(k_matches.loc[k_matches["query_source"] == "Paper_257_Real_UBQ", "query_id"].nunique()),
        "keller2008_unique_new_pos_matched": int(k_matches.loc[k_matches["query_source"] == "NewlyDiscovered_ge3Plat_Pos", "query_id"].nunique()),
        "keller2008_unique_new_neg_matched": int(k_matches.loc[k_matches["query_source"] == "NewlyDiscovered_ge3Plat_Neg", "query_id"].nunique()),
        "new_features_adduct_links_total_rows": int(len(links_df)),
        "new_features_adduct_links_unique_pos": int(links_df.loc[links_df["polarity"] == "Pos", "new_feature_id"].nunique()),
        "new_features_adduct_links_unique_neg": int(links_df.loc[links_df["polarity"] == "Neg", "new_feature_id"].nunique()),
        "new_features_direct_tableS8_S22_hits": int(links_df["link_type"].str.startswith("Direct_Paper").sum()),
    }
    with open(os.path.join(OUT_DIR, "annotations_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved annotations_summary.json!")


if __name__ == "__main__":
    main()
