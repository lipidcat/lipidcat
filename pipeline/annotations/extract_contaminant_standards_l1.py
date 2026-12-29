"""
Lipid CAT v0.3.0 — Step 3B-1: Authentic Contaminant Standards Extraction & Schymanski Level 1 Matching
======================================================================================================
Directly reads ALL 89 vendor raw `.d` directories under:
  raw_data\Contaminant_Standards\
    - Agilent_6546_QTOF (82 .d: ContStd-P770, PPG-P0071, ContStd-421, PPG-250Kdil, Triton-*)
    - Bruker_maXisII    (7 .d:  Siloxane-PDMS MS1 + CID20/40/60 B01/B02)

Strictly READ-ONLY on raw_data/, ref_db/, literature/, target_lists/, processed_data/others/.
Outputs to:
  processed_data\exploration\05_v030_annotation\level1_standards\

Key Engineering & Analytical Rigor:
  1. Handles all 4 Step 3A method defects explicitly:
     - Prefers PPG-P0071 CID40 -Redo bins (B01/05/09/13-Redo) when cleaner/higher-SNR than original bins.
     - Deduplicates PPG-P0071 CID60 B05==B06 duplicate inclusion list cleanly.
     - Skips/logs the 4 operator m/z typos (P770 B07 844.5960 -> 884.5960; PPG B12 1001.3167 -> 1101.3167;
       PPG B11 645.4944 dead MS1=0; Bruker PDMS B01 177.4607 -> 1722.4607).
     - Handles Agilent StorageMode=Both cleanly: selects apex strictly from non-empty centroid scans
       (never raw profile Tic) and applies strict >=20.5 mDa de-splitting (removing +5-7/+51 mDa side-lobes).
  2. RT Calibration:
     - Agilent Mar 2025 -> v0.2.0 Dionex RT via verified rt_mapping_agilent_vs_bruker.json (<=0.10 min drift).
     - Bruker Oct 2025 PDMS -> v0.2.0 Dionex RT bridged via shared Linear (L7-L19) & Cyclic (D14-D20) PDMS
       anchors measured on RT-calibrated Agilent ContStd-421 (2025-03-15), preserving both raw & bridged RT.
  3. RDKit Formula / SMILES / InChIKey validation (<2 mDa tolerance; SMILES/InChIKey populated ONLY for
     chemically unambiguous structures; regio/stereoisomer mixtures explicitly noted).
  4. Strict Schymanski Level 1 matching + Negative Disproof audit against ref_db/lipid_cat_v0.2.0.sqlite.
"""
import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))

import os
import sys
import re
import glob
import json
import math
import time
import html
import sqlite3
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey

# Ensure native vendor readers are importable
SCRIPT_DIR = Path(__file__).resolve().parent
PIPELINE_DIR = SCRIPT_DIR.parent
READERS_DIR = PIPELINE_DIR / "readers"
if str(READERS_DIR) not in sys.path:
    sys.path.insert(0, str(READERS_DIR))

from agilent_reader import AgilentReader, parse_inclusion_list
from baf_reader import BafReader

# ==============================================================================
# PATHS (STRICTLY READ-ONLY INPUTS; GITIGNORED OUTPUT DIRECTORY)
# ==============================================================================
RAW_ROOT = Path(str(_REPO_ROOT / "raw_data/Contaminant_Standards"))
AGILENT_DIR = RAW_ROOT / "Agilent_6546_QTOF"
BRUKER_DIR = RAW_ROOT / "Bruker_maXisII"
AGILENT_RT_MAP_JSON = Path(
    str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step2_ms1/rt_mapping_agilent_vs_bruker.json")
)
V020_SQLITE = Path(str(_REPO_ROOT / "ref_db/lipid_cat_v0.2.0.sqlite"))
OUT_DIR = Path(str(_REPO_ROOT / "processed_data/exploration/05_v030_annotation/level1_standards"))
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ==============================================================================
# EXACT IUPAC MONOISOTOPIC MASSES & CONSTANTS
# ==============================================================================
M_C = 12.0000000
M_H = 1.00782503223
M_N = 14.00307400443
M_O = 15.99491461957
M_Na = 22.9897692820
M_K = 38.9637064864
M_Cl = 34.968852682
M_Si = 27.97692653465
E_MASS = 0.000548579909

H_ION = M_H - E_MASS
NH4_ION = M_N + 4 * M_H - E_MASS
NA_ION = M_Na - E_MASS
K_ION = M_K - E_MASS
ACN_MASS = 2 * M_C + 3 * M_H + M_N
ACN_NH4_ION = ACN_MASS + NH4_ION
HCOO_ION = M_C + M_H + 2 * M_O + E_MASS
CL_ION = M_Cl + E_MASS
NO3_ION = M_N + 3 * M_O + E_MASS

M_H2O = 2 * M_H + M_O
M_EO = 2 * M_C + 4 * M_H + M_O        # 44.02621475
M_PO = 3 * M_C + 6 * M_H + M_O        # 58.04186481
M_DMS = 2 * M_C + 6 * M_H + M_O + M_Si  # 74.01879135
M_OCTPH = 14 * M_C + 22 * M_H + M_O   # 206.1670653
M_DIOCTPH = 22 * M_C + 38 * M_H + M_O # 318.2922658
M_ME_CAP = 6 * M_C + 18 * M_H + M_O + 2 * M_Si  # 162.089618 (Me3Si-O-SiMe3)

DM_C13 = 1.003354835
DM_SI29 = 0.999568168
DM_SI_AVG1 = 1.0008  # typical M+1 shift for high-n PDMS (29Si + 13C blend)
DM_SI_AVG2 = 2.0005  # typical M+2 shift for high-n PDMS (30Si + 29Si2 + 13C2 blend)

# Known instrument-method operator typos confirmed in Step 3A
KNOWN_TYPO_TARGETS = [
    # (std_token, bin_prefix, approx_mz, reason)
    ("ContStd-P770", "B07", 844.5960, "Operator typo for 884.5960 (Triton X-100 n=15 [M+NH4]+; MS1 confirms 884.596=453k vs 844.596=noise)"),
    ("PPG-P0071", "B12", 1001.3167, "Operator typo for 1101.3167 (PPG(37) [M+2NH4]2+ M+1 @ 6.69m)"),
    ("PPG-P0071", "B11", 645.4944, "Operator typo / dead target (MS1=0 @ 4.05m; pure noise MS2 bp~523)"),
    ("Siloxane-PDMS", "B01", 177.4607, "Operator typo for 1722.4607 (Cyclic PDMS D23 [M+NH4]+ M+2 @ 20.80m; D23 [M+ACN+NH4]+ present in B02)"),
]


def clean_str(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return ""
    s = str(val).strip()
    if s.lower() in ("nan", "none", "null", "na", "n/a"):
        return ""
    return re.sub(r"\s+", " ", s)


def is_known_typo(std_token, rep_token, target_mz):
    for st, bp, tmz, reason in KNOWN_TYPO_TARGETS:
        if st == std_token and rep_token.startswith(bp) and abs(target_mz - tmz) < 0.02:
            return reason
    return ""


# ==============================================================================
# RDKIT STRUCTURE GENERATOR & FORMULA VALIDATOR (<2 mDa GUARANTEED)
# ==============================================================================
_RDKIT_CACHE = {}


def rdkit_validate_smiles(smiles, expected_mass, expected_formula=None):
    if smiles in _RDKIT_CACHE:
        return _RDKIT_CACHE[smiles]
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit failed to parse SMILES: {smiles}")
    exact_m = float(Descriptors.ExactMolWt(mol))
    calc_f = rdMolDescriptors.CalcMolFormula(mol)
    ik = MolToInchiKey(mol)
    canon_smi = Chem.MolToSmiles(mol, canonical=True)
    err_mda = abs(exact_m - expected_mass) * 1000.0
    if err_mda >= 2.0:
        raise ValueError(f"RDKit mass error {err_mda:.4f} mDa >= 2 mDa for {smiles} ({calc_f})")
    if expected_formula and calc_f != expected_formula:
        raise ValueError(f"RDKit formula mismatch: got {calc_f}, expected {expected_formula}")
    res = (exact_m, calc_f, canon_smi, ik, round(err_mda, 5))
    _RDKIT_CACHE[smiles] = res
    return res


def get_chemical_metadata(series_key, n=None):
    """
    Return RDKit-validated metadata dict for a known authentic standard compound/oligomer.
    SMILES & InChIKey are populated ONLY when the structure is chemically unambiguous;
    regioisomer/stereoisomer polymer mixtures validate exact formula via RDKit representative
    and set smiles='', inchikey='' with an explicit structure_ambiguity_note.
    """
    if series_key == "Cyclic_PDMS":
        # (C2H6OSi)n
        smi = "C[Si]1(C)" + "O[Si](C)(C)" * (n - 1) + "O1"
        exp_m = n * M_DMS
        exp_f = f"C{2*n}H{6*n}O{n}Si{n}"
        exact_m, calc_f, canon_smi, ik, err_mda = rdkit_validate_smiles(smi, exp_m, exp_f)
        return {
            "chemical_name": f"Cyclic PDMS D{n} [Poly(dimethylsiloxane) cyclic {n}-mer]",
            "chemical_class": "polymer_PDMS_cyclic",
            "series_id": "STD_PDMS_CYCLIC",
            "oligomer_n": n,
            "formula": calc_f,
            "exact_neutral_mass": round(exact_m, 6),
            "smiles": canon_smi,
            "inchikey": ik,
            "rdkit_validated": True,
            "rdkit_mass_err_mda": err_mda,
            "structure_ambiguity_note": "",
        }
    elif series_key == "Linear_PDMS":
        # HO-(SiMe2O)n-H
        smi = "O" + "[Si](C)(C)O" * n
        exp_m = M_H2O + n * M_DMS
        exp_f = f"C{2*n}H{6*n+2}O{n+1}Si{n}"
        exact_m, calc_f, canon_smi, ik, err_mda = rdkit_validate_smiles(smi, exp_m, exp_f)
        return {
            "chemical_name": f"Linear PDMS L{n} [alpha,omega-Dihydroxypolydimethylsiloxane {n}-mer]",
            "chemical_class": "polymer_PDMS_linear",
            "series_id": "STD_PDMS_LINEAR",
            "oligomer_n": n,
            "formula": calc_f,
            "exact_neutral_mass": round(exact_m, 6),
            "smiles": canon_smi,
            "inchikey": ik,
            "rdkit_validated": True,
            "rdkit_mass_err_mda": err_mda,
            "structure_ambiguity_note": "",
        }
    elif series_key == "MeCapped_PDMS":
        # Me3SiO-(SiMe2O)n-SiMe3
        smi = "C[Si](C)(C)" + "O[Si](C)(C)" * n + "O[Si](C)(C)C"
        exp_m = M_ME_CAP + n * M_DMS
        exp_f = f"C{2*n+6}H{6*n+18}O{n+1}Si{n+2}"
        exact_m, calc_f, canon_smi, ik, err_mda = rdkit_validate_smiles(smi, exp_m, exp_f)
        return {
            "chemical_name": f"Methyl-capped PDMS MD{n}M [Trimethylsiloxy-terminated PDMS {n}-mer]",
            "chemical_class": "polymer_PDMS_mecapped",
            "series_id": "STD_PDMS_MECAPPED",
            "oligomer_n": n,
            "formula": calc_f,
            "exact_neutral_mass": round(exact_m, 6),
            "smiles": canon_smi,
            "inchikey": ik,
            "rdkit_validated": True,
            "rdkit_mass_err_mda": err_mda,
            "structure_ambiguity_note": "",
        }
    elif series_key == "Triton_X100":
        # 4-(1,1,3,3-tetramethylbutyl)phenyl-(OCH2CH2)n-OH
        smi = "CC(C)(C)CC(C)(C)c1ccc(" + "OCC" * n + "O)cc1"
        exp_m = M_OCTPH + n * M_EO
        exp_f = f"C{14+2*n}H{22+4*n}O{1+n}"
        exact_m, calc_f, canon_smi, ik, err_mda = rdkit_validate_smiles(smi, exp_m, exp_f)
        return {
            "chemical_name": f"Triton X-100 EO({n}) [4-(1,1,3,3-Tetramethylbutyl)phenyl-polyethylene glycol n={n}]",
            "chemical_class": "surfactant_octylphenol_ethoxylate",
            "series_id": "STD_TRITON_X100",
            "oligomer_n": n,
            "formula": calc_f,
            "exact_neutral_mass": round(exact_m, 6),
            "smiles": canon_smi,
            "inchikey": ik,
            "rdkit_validated": True,
            "rdkit_mass_err_mda": err_mda,
            "structure_ambiguity_note": "",
        }
    elif series_key == "DiOctPh_EO":
        # 2,4-di-(1,1,3,3-tetramethylbutyl)phenyl-(OCH2CH2)n-OH (commercial regioisomer mix -> formula validated only)
        rep_smi = "CC(C)(C)CC(C)(C)c1ccc(" + "OCC" * n + "O)c(C(C)(C)CC(C)(C)C)c1"
        exp_m = M_DIOCTPH + n * M_EO
        exp_f = f"C{22+2*n}H{38+4*n}O{1+n}"
        exact_m, calc_f, _, _, err_mda = rdkit_validate_smiles(rep_smi, exp_m, exp_f)
        return {
            "chemical_name": f"Di-tert-octylphenol ethoxylate EO({n}) [Triton X-100 di-octyl byproduct n={n}]",
            "chemical_class": "surfactant_dioctylphenol_ethoxylate",
            "series_id": "STD_TRITON_DIOCTPH_EO",
            "oligomer_n": n,
            "formula": calc_f,
            "exact_neutral_mass": round(exact_m, 6),
            "smiles": "",
            "inchikey": "",
            "rdkit_validated": True,
            "rdkit_mass_err_mda": err_mda,
            "structure_ambiguity_note": "Commercial di-tert-octylphenol ethoxylate positional isomer mixture (predominantly 2,4-di-tert-octyl); SMILES/InChIKey intentionally omitted",
        }
    elif series_key == "PPG_diol":
        # H-(C3H6O)n-OH: head-to-tail representative validated by RDKit for exact formula/mass
        rep_smi = "O" + "CC(C)O" * n
        exp_m = M_H2O + n * M_PO
        exp_f = f"C{3*n}H{6*n+2}O{n+1}"
        exact_m, calc_f, _, _, err_mda = rdkit_validate_smiles(rep_smi, exp_m, exp_f)
        return {
            "chemical_name": f"PPG({n}) [Polypropylene glycol diol {n}-mer]",
            "chemical_class": "polymer_PPG",
            "series_id": "STD_PPG_DIOL",
            "oligomer_n": n,
            "formula": calc_f,
            "exact_neutral_mass": round(exact_m, 6),
            "smiles": "",
            "inchikey": "",
            "rdkit_validated": True,
            "rdkit_mass_err_mda": err_mda,
            "structure_ambiguity_note": f"PPG oligomer regioisomer/stereoisomer mixture (H-[C3H6O]{n}-OH); SMILES/InChIKey intentionally omitted",
        }
    elif series_key == "PPG_dehyd":
        # Unsaturated allyl/propenyl-PPG or cyclic PPG: [C3H6O]n (exact formula C_{3n}H_{6n}O_n)
        rep_smi = "C=CCO" + "CC(C)O" * (n - 1) if n >= 1 else ""
        exp_m = n * M_PO
        exp_f = f"C{3*n}H{6*n}O{n}"
        exact_m, calc_f, _, _, err_mda = rdkit_validate_smiles(rep_smi, exp_m, exp_f)
        return {
            "chemical_name": f"PPG-dehyd({n}) [Unsaturated/allyl-PPG or cyclic PPG {n}-mer]",
            "chemical_class": "polymer_PPG_dehydrated",
            "series_id": "STD_PPG_DEHYD",
            "oligomer_n": n,
            "formula": calc_f,
            "exact_neutral_mass": round(exact_m, 6),
            "smiles": "",
            "inchikey": "",
            "rdkit_validated": True,
            "rdkit_mass_err_mda": err_mda,
            "structure_ambiguity_note": f"Commercial PPG unsaturated (allyl/propenyl-terminated) or cyclic oligomer [C3H6O]{n}; regio/stereoisomers unresolved, SMILES/InChIKey omitted",
        }
    elif series_key == "Dicyclohexylamine":
        smi = "C1CCC(CC1)NC2CCCCC2"
        exp_m = 12 * M_C + 23 * M_H + M_N
        exp_f = "C12H23N"
        exact_m, calc_f, canon_smi, ik, err_mda = rdkit_validate_smiles(smi, exp_m, exp_f)
        return {
            "chemical_name": "Dicyclohexylamine",
            "chemical_class": "industrial_amine_additive",
            "series_id": "STD_CONTSTD421_DCHA",
            "oligomer_n": 1,
            "formula": calc_f,
            "exact_neutral_mass": round(exact_m, 6),
            "smiles": canon_smi,
            "inchikey": ik,
            "rdkit_validated": True,
            "rdkit_mass_err_mda": err_mda,
            "structure_ambiguity_note": "",
        }
    else:
        return {
            "chemical_name": series_key,
            "chemical_class": "surfactant_ethoxylate_minor",
            "series_id": "STD_TRITON_MINOR_EO",
            "oligomer_n": n if n is not None else 0,
            "formula": "",
            "exact_neutral_mass": np.nan,
            "smiles": "",
            "inchikey": "",
            "rdkit_validated": False,
            "rdkit_mass_err_mda": np.nan,
            "structure_ambiguity_note": "Technical-grade Triton X-100 hydrophobic ethoxylate minor series (+44.0262 Da EO ladder @ 6.18m); exact core unverified",
        }


# ==============================================================================
# TARGET FORMULA & ISOTOPE IDENTIFIER (EXACT MATCH FOR P770, PPG-P0071, PDMS)
# ==============================================================================
def identify_p770_target(target_mz, sched_rt):
    # 1. Triton X-100 [M+NH4]+ (n=1..22)
    for n in range(1, 25):
        tmz = M_OCTPH + n * M_EO + NH4_ION
        if abs(target_mz - tmz) / tmz * 1e6 <= 12.0:
            meta = get_chemical_metadata("Triton_X100", n)
            return meta, "[M+NH4]+", 1, "M0", tmz, tmz
    # 2. Di-tert-octylphenol ethoxylate [M+NH4]+ (n=1..20)
    for n in range(1, 22):
        tmz = M_DIOCTPH + n * M_EO + NH4_ION
        if abs(target_mz - tmz) / tmz * 1e6 <= 12.0:
            meta = get_chemical_metadata("DiOctPh_EO", n)
            return meta, "[M+NH4]+", 1, "M0", tmz, tmz
    # 3. Minor EO series in technical Triton X-100 @ 6.18m (998.68 + k*44.0262)
    for k in range(0, 6):
        if abs(target_mz - (998.680 + k * M_EO)) < 0.02:
            meta = get_chemical_metadata(f"Triton X-100 hydrophobic EO byproduct (+{k} EO, m/z {target_mz:.2f})", k)
            return meta, "[M+NH4]+", 1, "M0", target_mz, target_mz
    meta = get_chemical_metadata(f"ContStd-P770 target {target_mz:.4f}", 0)
    return meta, "[M+NH4]+", 1, "M0", target_mz, target_mz


def identify_ppg_target(target_mz, sched_rt):
    """
    Assign exact PPG oligomer n, charge state z (1..4), adduct, and isotope tag (M0 vs 13C M+1/M+2).
    """
    best = None
    for s_key, core in [("PPG_diol", M_H2O), ("PPG_dehyd", 0.0)]:
        for z in (1, 2, 3, 4):
            adduct_opts = [(f"[M+{z}NH4]{z}+" if z > 1 else "[M+NH4]+", z * NH4_ION)]
            if z == 1:
                adduct_opts.extend([("[M+Na]+", NA_ION), ("[M+H]+", H_ION), ("[M+K]+", K_ION)])
            else:
                adduct_opts.append((f"[M+{z-1}NH4+Na]{z}+", (z - 1) * NH4_ION + NA_ION))
                adduct_opts.append((f"[M+{z-1}NH4+H]{z}+", (z - 1) * NH4_ION + H_ION))
            for aname, amass in adduct_opts:
                for iso in (0, 1, 2):
                    est_n = round((target_mz * z - amass - core - iso * DM_C13) / M_PO)
                    if est_n < 4 or est_n > 65:
                        continue
                    # Isotope sanity: M+1 only expected when C_count >= 60 (n>=20); M+2 when C_count >= 110 (n>=37)
                    if iso == 1 and est_n < 18:
                        continue
                    if iso == 2 and est_n < 35:
                        continue
                    m0_mz = (core + est_n * M_PO + amass) / z
                    iso_mz = (core + est_n * M_PO + amass + iso * DM_C13) / z
                    ppm = abs(target_mz - iso_mz) / iso_mz * 1e6
                    if ppm <= 12.0:
                        # Prefer PPG_diol > PPG_dehyd, pure NH4 > mixed, lower iso, smaller ppm
                        prio = (
                            0 if s_key == "PPG_diol" else 1,
                            0 if "NH4" in aname and "Na" not in aname and "+H" not in aname else 1,
                            iso,
                            ppm,
                        )
                        if best is None or prio < best[0]:
                            iso_tag = "M0" if iso == 0 else f"13C_M+{iso}"
                            best = (prio, s_key, est_n, aname, z, iso_tag, m0_mz, iso_mz)
    if best is not None:
        _, s_key, n, aname, z, iso_tag, m0_mz, iso_mz = best
        meta = get_chemical_metadata(s_key, n)
        return meta, aname, z, iso_tag, m0_mz, iso_mz
    meta = get_chemical_metadata(f"PPG-P0071 target {target_mz:.4f}", 0)
    return meta, "[M+NH4]+", 1, "M0", target_mz, target_mz


def identify_bruker_pdms_target(target_mz, rep_token):
    """
    Assign exact Cyclic PDMS Dn oligomer, adduct ([M+NH4]+ in B01; [M+ACN+NH4]+ in B02),
    and explicit isotope tag (M0 vs M+1_Si29_C13 vs M+2_Si30_Si29_C13).
    """
    adduct = "[M+NH4]+" if rep_token == "B01" else "[M+ACN+NH4]+"
    amass = NH4_ION if rep_token == "B01" else ACN_NH4_ION
    best = None
    for n in range(6, 28):
        m0_mz = n * M_DMS + amass
        for iso, dm, itag in [
            (0, 0.0, "M0"),
            (1, DM_SI_AVG1, "M+1_Si29_C13"),
            (2, DM_SI_AVG2, "M+2_Si30_Si29_C13"),
        ]:
            iso_mz = m0_mz + dm
            ppm = abs(target_mz - iso_mz) / iso_mz * 1e6
            if ppm <= 15.0:
                if best is None or ppm < best[0]:
                    best = (ppm, n, itag, m0_mz, iso_mz)
    if best is not None:
        _, n, itag, m0_mz, iso_mz = best
        meta = get_chemical_metadata("Cyclic_PDMS", n)
        return meta, adduct, 1, itag, m0_mz, iso_mz
    meta = get_chemical_metadata(f"Siloxane-PDMS target {target_mz:.4f}", 0)
    return meta, adduct, 1, "M0", target_mz, target_mz


# ==============================================================================
# ZERO-ARTIFACT CONSENSUS SPECTRUM & COSINE ENGINE
# ==============================================================================
def compute_ms1_context(ms1_mzs, ms1_ints, prec_mz, iso_half=0.65, charge=1):
    if len(ms1_mzs) == 0:
        return 0.0, np.nan
    lo = int(np.searchsorted(ms1_mzs, prec_mz - iso_half))
    hi = int(np.searchsorted(ms1_mzs, prec_mz + iso_half))
    if lo >= hi:
        return 0.0, 0.0
    win_mzs = ms1_mzs[lo:hi]
    win_ints = ms1_ints[lo:hi]
    tot_int = float(np.sum(win_ints))
    if tot_int <= 0:
        return 0.0, 0.0
    tol = max(0.015, prec_mz * 20e-6)
    mask_p = np.abs(win_mzs - prec_mz) <= tol
    prec_int = float(np.max(win_ints[mask_p])) if np.any(mask_p) else 0.0
    # Include both negative (-k/z for M+1/M+2 targeted ions) and positive (+k/z) isotopologues of target charge z
    z = max(1, int(charge))
    step_z = 1.002 / z
    iso_mask = mask_p.copy()
    for k in range(-3, 5):
        if k == 0:
            continue
        dm = k * step_z
        if -iso_half - tol <= dm <= iso_half + tol:
            iso_mask |= (np.abs(win_mzs - (prec_mz + dm)) <= tol)
    purity = float(np.sum(win_ints[iso_mask]) / tot_int)
    return prec_int, purity


def enforce_min_spacing_greedy(peaks, min_sep_da=0.0205):
    """
    Intensity-descending greedy de-splitting guaranteeing ZERO peaks closer than min_sep_da
    (eliminates Agilent +5-7 mDa / +51 mDa MCP/ADC side-lobes and Bruker split centroids).
    """
    if len(peaks) <= 1:
        return sorted(peaks, key=lambda x: x[0])
    order = sorted(peaks, key=lambda x: x[1], reverse=True)
    kept = []
    for m, inten in order:
        if any(abs(m - km) < min_sep_da for km, _ in kept):
            continue
        kept.append((m, inten))
    kept.sort(key=lambda x: x[0])
    return kept


def build_clean_consensus(
    scans,
    ref_prec_mz,
    platform="Agilent",
    merge_tol_da=0.018,
    merge_tol_ppm=20.0,
    min_rel_int=0.5,
    min_sep_da=0.0205,
):
    """
    Zero-artifact consensus MS2 builder for both Agilent (StorageMode=Both) and Bruker (BAF).
    Guarantees:
      - Selects apex strictly from NON-EMPTY centroid scans (never profile baseline Tic).
      - Zero peaks > ref_prec_mz + 2.0 Da.
      - Zero <20 mDa splits (>= 20.5 mDa strict spacing).
      - Base peak = 100.0, rel >= 0.5%, ascending m/z.
    """
    nonempty = [s for s in scans if len(s["mzs"]) > 0 and s["cent_bp"] > 0]
    if not nonempty:
        return [], {
            "n_raw_scans": len(scans),
            "n_nonempty_scans": 0,
            "n_sel_scans": 0,
            "obs_rt_min": np.nan,
            "max_ms1_int": 0.0,
            "max_ms2_bp": 0.0,
            "precursor_purity": np.nan,
            "ms2_snr": 0.0,
            "n_peaks": 0,
            "n_non_prec_gt5pct": 0,
            "precursor_iso_frac": np.nan,
            "quality_tier": "D_NoMS2",
        }

    max_ms1 = max(s["ms1_int"] for s in nonempty)
    max_bp = max(s["cent_bp"] for s in nonempty)
    bp_floor = 250.0 if platform == "Agilent" else 120.0

    if max_ms1 >= 1000.0:
        sel = [s for s in nonempty if s["ms1_int"] >= 0.25 * max_ms1 and s["cent_bp"] >= bp_floor]
        if not sel:
            sel = [s for s in nonempty if s["ms1_int"] >= 0.10 * max_ms1 and s["cent_bp"] >= 0.5 * bp_floor]
    else:
        sel = []
    if not sel:
        sel = [s for s in nonempty if s["cent_bp"] >= 0.30 * max_bp and s["cent_bp"] >= bp_floor]
    if not sel:
        sel = [max(nonempty, key=lambda x: x["cent_bp"])]

    apex_scan = max(sel, key=lambda x: (x["cent_bp"], x["ms1_int"]))
    am, ai = apex_scan["mzs"], apex_scan["ints"]
    amask = (am <= ref_prec_mz + 2.0) & (ai > 0)
    am, ai = am[amask], ai[amask]

    if len(ai) >= 20:
        noise_est = float(np.median(np.sort(ai)[: len(ai) // 2]))
    elif len(ai) >= 5:
        noise_est = float(np.percentile(ai, 25))
    else:
        noise_est = 50.0
    noise_est = max(noise_est, 50.0 if platform == "Agilent" else 20.0)
    apex_bp = float(np.max(ai)) if len(ai) > 0 else 0.0
    snr = float(apex_bp / noise_est) if apex_bp > 0 else 0.0

    all_pts = []
    for si, s in enumerate(sel):
        mzs, ints = s["mzs"], s["ints"]
        smask = (mzs <= ref_prec_mz + 2.0) & (ints > 0)
        sm, si_arr = mzs[smask], ints[smask]
        if len(si_arr) == 0:
            continue
        sc_noise = float(np.median(np.sort(si_arr)[: len(si_arr) // 2])) if len(si_arr) >= 20 else noise_est
        sc_floor = max(100.0 if platform == "Agilent" else 30.0, 2.0 * max(sc_noise, 30.0))
        keep = si_arr >= sc_floor
        if not np.any(keep):
            keep = si_arr >= float(np.max(si_arr)) * 0.05
        for m, iv in zip(sm[keep], si_arr[keep]):
            all_pts.append((float(m), float(iv), si))

    purities = [s["purity"] for s in sel if not np.isnan(s["purity"])]
    med_purity = float(np.median(purities)) if purities else np.nan

    if not all_pts:
        return [], {
            "n_raw_scans": len(scans),
            "n_nonempty_scans": len(nonempty),
            "n_sel_scans": len(sel),
            "obs_rt_min": round(float(apex_scan["rt"]), 3),
            "max_ms1_int": round(float(max_ms1), 1),
            "max_ms2_bp": round(float(apex_bp), 1),
            "precursor_purity": round(med_purity, 3) if not np.isnan(med_purity) else np.nan,
            "ms2_snr": round(snr, 2),
            "n_peaks": 0,
            "n_non_prec_gt5pct": 0,
            "precursor_iso_frac": np.nan,
            "quality_tier": "D_NoMS2",
        }

    # Intensity-descending clustering across selected apex scans
    all_pts.sort(key=lambda x: x[1], reverse=True)
    clusters = []
    for m, iv, si in all_pts:
        tol = max(merge_tol_da, m * merge_tol_ppm * 1e-6)
        placed = False
        for c in clusters:
            cmz = c[0] / c[1]
            if abs(m - cmz) <= tol:
                c[0] += m * iv
                c[1] += iv
                c[2].add(si)
                placed = True
                break
        if not placed:
            clusters.append([m * iv, iv, {si}])

    n_sel = len(sel)
    max_c_int = max(c[1] for c in clusters)
    min_scans = max(2, math.ceil(0.30 * n_sel)) if n_sel >= 3 else 1

    kept = []
    for sum_wmz, sum_w, sset in clusters:
        cmz = sum_wmz / sum_w
        rel = sum_w / max_c_int * 100.0
        if (len(sset) >= min_scans or rel >= 10.0) and rel >= min_rel_int and cmz <= ref_prec_mz + 2.0:
            kept.append((cmz, sum_w))
    if not kept:
        kept = [
            (c[0] / c[1], c[1])
            for c in clusters
            if (c[1] / max_c_int * 100.0) >= min_rel_int and (c[0] / c[1]) <= ref_prec_mz + 2.0
        ]

    # Strict >= 20.5 mDa de-splitting
    kept = enforce_min_spacing_greedy(kept, min_sep_da=min_sep_da)
    kept = [(m, w) for m, w in kept if m <= ref_prec_mz + 2.0]
    if not kept:
        return [], {
            "n_raw_scans": len(scans),
            "n_nonempty_scans": len(nonempty),
            "n_sel_scans": n_sel,
            "obs_rt_min": round(float(apex_scan["rt"]), 3),
            "max_ms1_int": round(float(max_ms1), 1),
            "max_ms2_bp": round(float(apex_bp), 1),
            "precursor_purity": round(med_purity, 3) if not np.isnan(med_purity) else np.nan,
            "ms2_snr": round(snr, 2),
            "n_peaks": 0,
            "n_non_prec_gt5pct": 0,
            "precursor_iso_frac": np.nan,
            "quality_tier": "D_NoMS2",
        }

    max_k = max(w for _, w in kept)
    cons_peaks = [
        [round(m, 5), round(w / max_k * 100.0, 3)]
        for m, w in kept
        if (w / max_k * 100.0) >= min_rel_int
    ]
    # Re-normalize base peak exactly to 100.0
    bp_rel = max(p[1] for p in cons_peaks)
    cons_peaks = [[p[0], round(p[1] / bp_rel * 100.0, 3)] for p in cons_peaks]

    in_prec_iso = lambda m: (-0.5 <= (m - ref_prec_mz) <= 2.5)
    tot_i = sum(p[1] for p in cons_peaks)
    prec_iso_i = sum(p[1] for p in cons_peaks if in_prec_iso(p[0]))
    prec_iso_frac = prec_iso_i / tot_i if tot_i > 0 else 1.0
    n_np5 = sum(1 for p in cons_peaks if (not in_prec_iso(p[0])) and p[1] >= 5.0)

    # Quality tiering aligned with Lipid CAT v0.2.0
    min_bp_ok = 300.0 if platform == "Agilent" else 150.0
    if apex_bp < min_bp_ok or snr < 3.0:
        tier = "C_LowSignal"
    elif (not np.isnan(med_purity)) and med_purity < 0.70 and max_ms1 >= 1000.0:
        tier = "B1_Chimeric"
    elif (prec_iso_frac > 0.85 and n_np5 <= 1) or len(cons_peaks) < 2 or n_np5 == 0:
        tier = "B2_LowFrag"
    else:
        tier = "A_High"

    return cons_peaks, {
        "n_raw_scans": len(scans),
        "n_nonempty_scans": len(nonempty),
        "n_sel_scans": n_sel,
        "obs_rt_min": round(float(apex_scan["rt"]), 3),
        "max_ms1_int": round(float(max_ms1), 1),
        "max_ms2_bp": round(float(apex_bp), 1),
        "precursor_purity": round(med_purity, 3) if not np.isnan(med_purity) else np.nan,
        "ms2_snr": round(snr, 2),
        "n_peaks": len(cons_peaks),
        "n_non_prec_gt5pct": int(n_np5),
        "precursor_iso_frac": round(prec_iso_frac, 4),
        "quality_tier": tier,
    }


def cosine_noprec(p1, p2, prec_mz, min_mz=50.0, tol=None):
    """
    Greedy 1-to-1 non-precursor cosine similarity with mass-adaptive HRMS tolerance:
    tol(m) = min(0.020, max(0.008, m * 25e-6)) when tol is None (cleanly separates
    PPG 59.0491 C3H7O+ from mobile-phase 59.0609 ACN+NH4+ at 8 mDa while allowing 20 mDa at >=800 Da).
    """
    def prep(p):
        arr = np.array(
            [[m, iv] for m, iv in p if m >= min_mz and not (-0.5 <= (m - prec_mz) <= 2.5)],
            dtype=np.float64,
        )
        return arr

    a, b = prep(p1), prep(p2)
    na, nb = len(a), len(b)
    if na == 0 or nb == 0:
        return np.nan, 0, na, nb
    pairs = []
    for i in range(na):
        m_i = a[i, 0]
        t_i = tol if tol is not None else min(0.020, max(0.008, m_i * 25e-6))
        for j in range(nb):
            if abs(m_i - b[j, 0]) <= t_i:
                pairs.append((float(a[i, 1] * b[j, 1]), i, j))
    if not pairs:
        return 0.0, 0, na, nb
    pairs.sort(reverse=True)
    ua, ub, dot, nm = set(), set(), 0.0, 0
    for prod, i, j in pairs:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            dot += prod
            nm += 1
    denom = float(np.linalg.norm(a[:, 1]) * np.linalg.norm(b[:, 1]))
    return (dot / denom if denom > 0 else 0.0), nm, na, nb


def cosine_with_prec(p1, p2, min_mz=50.0, tol=0.02):
    """Greedy 1-to-1 cosine similarity including precursor ion."""
    a = np.array([[m, iv] for m, iv in p1 if m >= min_mz], dtype=np.float64)
    b = np.array([[m, iv] for m, iv in p2 if m >= min_mz], dtype=np.float64)
    if len(a) == 0 or len(b) == 0:
        return np.nan, 0
    pairs = []
    for i in range(len(a)):
        for j in range(len(b)):
            if abs(a[i, 0] - b[j, 0]) <= tol:
                pairs.append((float(a[i, 1] * b[j, 1]), i, j))
    if not pairs:
        return 0.0, 0
    pairs.sort(reverse=True)
    ua, ub, dot, nm = set(), set(), 0.0, 0
    for prod, i, j in pairs:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            dot += prod
            nm += 1
    denom = float(np.linalg.norm(a[:, 1]) * np.linalg.norm(b[:, 1]))
    return (dot / denom if denom > 0 else 0.0), nm


# ==============================================================================
# HELPER: BRUKER INCLUSION LIST LOADER & AGILENT RT MAP
# ==============================================================================
def load_bruker_inclusion_list(d_path):
    rtmls = glob.glob(os.path.join(str(d_path), "*.m", "RetTimeMassListFile.Method"))
    targets = []
    if not rtmls:
        return targets
    txt = open(rtmls[0], encoding="utf-8", errors="replace").read()
    for idx, m in enumerate(re.finditer(r"<CRetTimeMass>(.*?)</CRetTimeMass>", txt, re.S)):
        blk = m.group(1)
        mb = re.search(r"<MassBegin>([^<]+)</MassBegin>", blk)
        me = re.search(r"<MassEnd>([^<]+)</MassEnd>", blk)
        tm = re.search(r"<Time>([^<]+)</Time>", blk)
        tl = re.search(r"<Tolerance>([^<]+)</Tolerance>", blk)
        if mb and me:
            mz = 0.5 * (float(mb.group(1)) + float(me.group(1)))
            rt_m = float(tm.group(1)) / 60000.0 if tm else 0.0
            rt_tol = float(tl.group(1)) / 60000.0 if tl else 0.2
            targets.append({
                "row_idx": idx,
                "target_mz": mz,
                "sched_rt_min": rt_m,
                "delta_rt_min": rt_tol,
            })
    return targets


class AgilentRtMapper:
    """Piecewise-linear LOWESS knot mapper from Agilent 1290 II RT -> Bruker Dionex canonical RT."""
    def __init__(self, json_path):
        d = json.load(open(json_path, encoding="utf-8"))
        self.k_br = np.array(d["knots_bruker_rt"], dtype=np.float64)
        self.k_ag = np.array(d["knots_agilent_rt"], dtype=np.float64)
        self.summary = d["summary"]

    def agilent_to_dionex(self, ag_rt):
        if ag_rt is None or not np.isfinite(ag_rt):
            return np.nan
        # Linearly extrapolate smoothly outside knot bounds using boundary slope
        if ag_rt < self.k_ag[0]:
            slope = (self.k_br[1] - self.k_br[0]) / (self.k_ag[1] - self.k_ag[0])
            return float(self.k_br[0] + slope * (ag_rt - self.k_ag[0]))
        if ag_rt > self.k_ag[-1]:
            slope = (self.k_br[-1] - self.k_br[-2]) / (self.k_ag[-1] - self.k_ag[-2])
            return float(self.k_br[-1] + slope * (ag_rt - self.k_ag[-1]))
        return float(np.interp(ag_rt, self.k_ag, self.k_br))


# ==============================================================================
# STAGE 1: EXTRACT ALL 9 AGILENT MS1 + 1 BRUKER MS1 APEX TABLES & BUILD RT BRIDGE
# ==============================================================================
def build_ms1_probe_list(std_token, polarity):
    """Build exact-mass probe list (key, series_key, n, adduct, z, iso_tag, m0_mz, probe_mz) for MS1 standards."""
    probes = []
    if std_token == "ContStd-421" and polarity == "Pos":
        # Linear PDMS L5..L21 + Cyclic PDMS D7..D22 + Dicyclohexylamine (note: MeCapped MDnM is NOT in ContStd-421; it is in Bruker Siloxane-PDMS!)
        for n in range(5, 22):
            for aname, am in [("[M+NH4]+", NH4_ION), ("[M+ACN+NH4]+", ACN_NH4_ION)]:
                m0 = M_H2O + n * M_DMS + am
                probes.append(("Linear_PDMS", n, aname, 1, "M0", m0, m0))
                if n >= 12:
                    probes.append(("Linear_PDMS", n, aname, 1, "M+1_Si29_C13", m0, m0 + DM_SI_AVG1))
                if n >= 14:
                    probes.append(("Linear_PDMS", n, aname, 1, "M+2_Si30_Si29_C13", m0, m0 + DM_SI_AVG2))
        for n in range(7, 23):
            for aname, am in [("[M+NH4]+", NH4_ION), ("[M+ACN+NH4]+", ACN_NH4_ION)]:
                m0 = n * M_DMS + am
                probes.append(("Cyclic_PDMS", n, aname, 1, "M0", m0, m0))
                if n >= 12:
                    probes.append(("Cyclic_PDMS", n, aname, 1, "M+1_Si29_C13", m0, m0 + DM_SI_AVG1))
                if n >= 14:
                    probes.append(("Cyclic_PDMS", n, aname, 1, "M+2_Si30_Si29_C13", m0, m0 + DM_SI_AVG2))
        dcha_mz = 12 * M_C + 23 * M_H + M_N + H_ION
        probes.append(("Dicyclohexylamine", 1, "[M+H]+", 1, "M0", dcha_mz, dcha_mz))
    elif std_token == "Siloxane-PDMS" and polarity == "Pos":
        for n in range(5, 26):
            # Probe [M+NH4]+ and [M+ACN+NH4]+ only for Cyclic_PDMS (avoid [M+H]+ which hits exact-mass
            # Linear_PDMS [M+H-H2O]+ / [M+H-H2O-D2]+ in-source fragments 5-7 min earlier, and noisy [M+Na]+!)
            for aname, am in [("[M+NH4]+", NH4_ION), ("[M+ACN+NH4]+", ACN_NH4_ION)]:
                m0 = n * M_DMS + am
                probes.append(("Cyclic_PDMS", n, aname, 1, "M0", m0, m0))
                if n >= 14:
                    probes.append(("Cyclic_PDMS", n, aname, 1, "M+1_Si29_C13", m0, m0 + DM_SI_AVG1))
                    probes.append(("Cyclic_PDMS", n, aname, 1, "M+2_Si30_Si29_C13", m0, m0 + DM_SI_AVG2))
        for n in range(5, 22):
            for aname, am in [("[M+NH4]+", NH4_ION), ("[M+ACN+NH4]+", ACN_NH4_ION), ("[M+Na]+", NA_ION)]:
                m0 = M_H2O + n * M_DMS + am
                probes.append(("Linear_PDMS", n, aname, 1, "M0", m0, m0))
                if n >= 12 and aname == "[M+NH4]+":
                    probes.append(("Linear_PDMS", n, aname, 1, "M+1_Si29_C13", m0, m0 + DM_SI_AVG1))
                if n >= 14 and aname == "[M+NH4]+":
                    probes.append(("Linear_PDMS", n, aname, 1, "M+2_Si30_Si29_C13", m0, m0 + DM_SI_AVG2))
        for n in range(5, 20):
            # Probe [M+NH4]+ only for MeCapped_PDMS (avoid [M+Na]+ which is within 3 mDa of Linear L_{n+2} [M+NH4]+ M+1!)
            m0 = M_ME_CAP + n * M_DMS + NH4_ION
            probes.append(("MeCapped_PDMS", n, "[M+NH4]+", 1, "M0", m0, m0))
    elif std_token.startswith("Triton"):
        if polarity == "Pos":
            for n in range(1, 22):
                for aname, am in [("[M+NH4]+", NH4_ION), ("[M+H]+", H_ION), ("[M+Na]+", NA_ION)]:
                    m0 = M_OCTPH + n * M_EO + am
                    probes.append(("Triton_X100", n, aname, 1, "M0", m0, m0))
            for n in range(1, 16):
                for aname, am in [("[M+NH4]+", NH4_ION), ("[M+H]+", H_ION)]:
                    m0 = M_DIOCTPH + n * M_EO + am
                    probes.append(("DiOctPh_EO", n, aname, 1, "M0", m0, m0))
        else:
            for n in range(1, 20):
                for aname, am in [("[M+HCOO]-", HCOO_ION), ("[M+Cl]-", CL_ION), ("[M+NO3]-", NO3_ION)]:
                    m0 = M_OCTPH + n * M_EO + am
                    probes.append(("Triton_X100", n, aname, -1, "M0", m0, m0))
    elif std_token.startswith("PPG"):
        if polarity == "Pos":
            for n in range(4, 30):
                for aname, am in [("[M+NH4]+", NH4_ION), ("[M+Na]+", NA_ION), ("[M+K]+", K_ION), ("[M+H]+", H_ION)]:
                    m0 = M_H2O + n * M_PO + am
                    probes.append(("PPG_diol", n, aname, 1, "M0", m0, m0))
            for n in range(18, 52):
                m0 = (M_H2O + n * M_PO + 2 * NH4_ION) / 2.0
                probes.append(("PPG_diol", n, "[M+2NH4]2+", 2, "M0", m0, m0))
            for n in range(8, 19):
                m0 = n * M_PO + NH4_ION
                probes.append(("PPG_dehyd", n, "[M+NH4]+", 1, "M0", m0, m0))
        else:
            for n in range(4, 25):
                for aname, am in [("[M+HCOO]-", HCOO_ION), ("[M+Cl]-", CL_ION)]:
                    m0 = M_H2O + n * M_PO + am
                    probes.append(("PPG_diol", n, aname, -1, "M0", m0, m0))
    return probes


def extract_agilent_ms1_file(d_path, std_token, polarity, rep_token, rt_mapper):
    t0 = time.perf_counter()
    probes = build_ms1_probe_list(std_token, polarity)
    best = {i: [0.0, np.nan, np.nan, 0] for i in range(len(probes))}
    n_ms1 = 0
    with AgilentReader(str(d_path)) as r:
        recs = r.get_scan_records(rt_min_lo=0.2, rt_min_hi=25.5)
        ms1_recs = [x for x in recs if x["ms_level"] == 1]
        n_ms1 = len(ms1_recs)
        for rec in ms1_recs:
            mzs, ints = r.get_centroid_spectrum(rec["scan_idx"])
            if len(mzs) == 0:
                continue
            rt = rec["rt_min"]
            for i, p in enumerate(probes):
                pmz = p[6]
                tol = max(0.010, pmz * 15e-6)
                lo = int(np.searchsorted(mzs, pmz - tol))
                hi = int(np.searchsorted(mzs, pmz + tol))
                if hi > lo:
                    j = lo + int(np.argmax(ints[lo:hi]))
                    iv = float(ints[j])
                    if iv >= 1000.0:
                        best[i][3] += 1
                    if iv > best[i][0]:
                        best[i][0] = iv
                        best[i][1] = rt
                        best[i][2] = float(mzs[j])
    elapsed = time.perf_counter() - t0
    rows = []
    for i, p in enumerate(probes):
        iv, rt, omz, nsc = best[i]
        # Require real chromatographic peak (>=2500 int, detected in >=2 scans, not continuous bleed <30% of scans)
        if iv >= 2500.0 and nsc >= 2 and nsc < max(10, int(0.30 * max(1, n_ms1))):
            s_key, n, aname, z, itag, m0_mz, pmz = p
            cmeta = get_chemical_metadata(s_key, n)
            rows.append({
                "platform": "Agilent_6546_QTOF",
                "source_file": d_path.name,
                "std_token": std_token,
                "polarity": polarity,
                "rep_token": rep_token,
                "series_key": s_key,
                "oligomer_n": n,
                "chemical_name": cmeta["chemical_name"],
                "chemical_class": cmeta["chemical_class"],
                "formula": cmeta["formula"],
                "smiles": cmeta["smiles"],
                "inchikey": cmeta["inchikey"],
                "adduct": aname,
                "charge": z,
                "isotope_tag": itag,
                "theo_m0_mz": round(m0_mz, 5),
                "theo_probe_mz": round(pmz, 5),
                "obs_mz": round(omz, 5),
                "ppm_err": round((omz - pmz) / pmz * 1e6, 2),
                "obs_rt_min": round(rt, 3),
                "dionex_rt_min": round(rt_mapper.agilent_to_dionex(rt), 3),
                "rt_cal_source": "agilent_lowess_v020",
                "apex_int": round(iv, 1),
                "n_scans_gt1k": int(nsc),
            })
    qc = {
        "platform": "Agilent_6546_QTOF",
        "folder": d_path.name,
        "std_token": std_token,
        "polarity": polarity,
        "ms_type": "MS1",
        "ce_token": "Full",
        "rep_token": rep_token,
        "n_ms1_scans": n_ms1,
        "n_ms2_scans": 0,
        "n_targets": 0,
        "n_extracted": len(rows),
        "elapsed_sec": round(elapsed, 3),
        "status": "OK",
        "note": "",
    }
    return rows, qc


def extract_bruker_ms1_file(d_path):
    t0 = time.perf_counter()
    probes = build_ms1_probe_list("Siloxane-PDMS", "Pos")
    # Track [max_int, rt_at_max, mz_at_max, n_scans_gt1k, list_of_ints_for_chrom_check]
    best = {i: [0.0, np.nan, np.nan, 0, []] for i in range(len(probes))}
    n_ms1 = 0
    with BafReader(str(d_path)) as r:
        rows_tbl, _ = r.get_spectra_table()
        ms1_rows = [row for row in rows_tbl if row[2] == 1 and 12.0 <= row[1] <= 1560.0]
        n_ms1 = len(ms1_rows)
        for sid, rt_s, ak, parent, lmz, lint, pmz_id, pint_id in ms1_rows:
            mzs = r.read_double(lmz)
            ints = r.read_float(lint)
            if len(mzs) == 0:
                continue
            rt = rt_s / 60.0
            for i, p in enumerate(probes):
                pmz = p[6]
                tol = max(0.010, pmz * 12e-6)
                lo = int(np.searchsorted(mzs, pmz - tol))
                hi = int(np.searchsorted(mzs, pmz + tol))
                if hi > lo:
                    j = lo + int(np.argmax(ints[lo:hi]))
                    iv = float(ints[j])
                    if iv >= 1000.0:
                        best[i][3] += 1
                        best[i][4].append(iv)
                    if iv > best[i][0]:
                        best[i][0] = iv
                        best[i][1] = rt
                        best[i][2] = float(mzs[j])
    elapsed = time.perf_counter() - t0
    rows = []
    for i, p in enumerate(probes):
        iv, rt, omz, nsc, iv_list = best[i]
        # True chromatographic peak: >=2500 int, >=2 scans, and peak-width at 15% height < 25% of run (handles neat oil low-level tail!)
        n_hi = sum(1 for v in iv_list if v >= 0.15 * iv) if iv > 0 else 0
        if iv >= 2500.0 and nsc >= 2 and n_hi < max(10, int(0.25 * max(1, n_ms1))):
            s_key, n, aname, z, itag, m0_mz, pmz = p
            cmeta = get_chemical_metadata(s_key, n)
            rows.append({
                "platform": "Bruker_maXisII",
                "source_file": d_path.name,
                "std_token": "Siloxane-PDMS",
                "polarity": "Pos",
                "rep_token": "Rep01",
                "series_key": s_key,
                "oligomer_n": n,
                "chemical_name": cmeta["chemical_name"],
                "chemical_class": cmeta["chemical_class"],
                "formula": cmeta["formula"],
                "smiles": cmeta["smiles"],
                "inchikey": cmeta["inchikey"],
                "adduct": aname,
                "charge": z,
                "isotope_tag": itag,
                "theo_m0_mz": round(m0_mz, 5),
                "theo_probe_mz": round(pmz, 5),
                "obs_mz": round(omz, 5),
                "ppm_err": round((omz - pmz) / pmz * 1e6, 2),
                "obs_rt_min": round(rt, 3),
                "dionex_rt_min": np.nan,  # Filled via ContStd-421 bridge!
                "rt_cal_source": "bruker_oct2025_via_contstd421_bridge",
                "apex_int": round(iv, 1),
                "n_scans_gt1k": int(nsc),
            })
    qc = {
        "platform": "Bruker_maXisII",
        "folder": d_path.name,
        "std_token": "Siloxane-PDMS",
        "polarity": "Pos",
        "ms_type": "MS1",
        "ce_token": "Full",
        "rep_token": "Rep01",
        "n_ms1_scans": n_ms1,
        "n_ms2_scans": 0,
        "n_targets": 0,
        "n_extracted": len(rows),
        "elapsed_sec": round(elapsed, 3),
        "status": "OK",
        "note": "",
    }
    return rows, qc


def build_bruker_pdms_rt_bridge(ms1_df):
    """
    Bridge Oct-2025 Bruker Siloxane-PDMS RTs onto v0.2.0 Dionex RT using shared
    Linear PDMS (L7-L19) & Cyclic PDMS (D10-D20) ions measured on RT-calibrated Agilent ContStd-421.
    """
    c421 = ms1_df[(ms1_df["std_token"] == "ContStd-421") & (ms1_df["series_key"].isin(["Linear_PDMS", "Cyclic_PDMS"]))].copy()
    br = ms1_df[(ms1_df["std_token"] == "Siloxane-PDMS") & (ms1_df["series_key"].isin(["Linear_PDMS", "Cyclic_PDMS"]))].copy()

    # Median dionex_rt across ContStd-421 replicates per (series_key, oligomer_n, adduct, isotope_tag)
    c421_g = (
        c421.groupby(["series_key", "oligomer_n", "adduct", "isotope_tag"], as_index=False)
        .agg(
            ag_rt_min=("obs_rt_min", "median"),
            dionex_rt_min=("dionex_rt_min", "median"),
            c421_n_reps=("rep_token", "nunique"),
            c421_max_int=("apex_int", "max"),
        )
    )
    merged = pd.merge(
        br[["series_key", "oligomer_n", "adduct", "isotope_tag", "obs_rt_min", "apex_int"]],
        c421_g,
        on=["series_key", "oligomer_n", "adduct", "isotope_tag"],
        how="inner",
    )
    # Deduplicate to one clean anchor per (series_key, oligomer_n) preferring highest intensity & >=2 reps
    merged = merged.sort_values(["c421_n_reps", "c421_max_int", "apex_int"], ascending=[False, False, False])
    anchors = merged.drop_duplicates(["series_key", "oligomer_n"]).copy()
    anchors["shift_min"] = anchors["dionex_rt_min"] - anchors["obs_rt_min"]
    # Keep physically consistent anchors (positive Dionex - Oct2025 shift between 0.0 and 2.5 min)
    anchors = anchors[(anchors["shift_min"] >= 0.0) & (anchors["shift_min"] <= 2.5)].sort_values("obs_rt_min").reset_index(drop=True)

    # Collapse any nearly-identical Bruker RTs (<0.15 min apart) by averaging to keep piecewise-linear monotone
    knots_br, knots_dx = [], []
    for _, row in anchors.iterrows():
        br_rt = float(row["obs_rt_min"])
        dx_rt = float(row["dionex_rt_min"])
        if knots_br and abs(br_rt - knots_br[-1]) < 0.15:
            knots_br[-1] = 0.5 * (knots_br[-1] + br_rt)
            knots_dx[-1] = 0.5 * (knots_dx[-1] + dx_rt)
        else:
            knots_br.append(br_rt)
            knots_dx.append(dx_rt)

    # Enforce strict monotonicity of knots_dx
    for i in range(1, len(knots_dx)):
        if knots_dx[i] < knots_dx[i - 1]:
            knots_dx[i] = knots_dx[i - 1] + 0.01

    knots_br_arr = np.array(knots_br, dtype=np.float64)
    knots_dx_arr = np.array(knots_dx, dtype=np.float64)

    def map_fn(br_rt):
        if br_rt is None or not np.isfinite(br_rt):
            return np.nan
        if br_rt < knots_br_arr[0]:
            # Constant boundary offset at low RT end
            return float(br_rt + (knots_dx_arr[0] - knots_br_arr[0]))
        if br_rt > knots_br_arr[-1]:
            # Constant boundary offset at high RT end (around 20-21.5m)
            return float(br_rt + (knots_dx_arr[-1] - knots_br_arr[-1]))
        return float(np.interp(br_rt, knots_br_arr, knots_dx_arr))

    # Leave-one-out cross-validation residual of the bridge!
    loo_resids = []
    if len(knots_br_arr) >= 4:
        for i in range(1, len(knots_br_arr) - 1):
            kb = np.delete(knots_br_arr, i)
            kd = np.delete(knots_dx_arr, i)
            pred = float(np.interp(knots_br_arr[i], kb, kd))
            loo_resids.append(abs(pred - knots_dx_arr[i]))

    bridge_info = {
        "n_anchors": int(len(anchors)),
        "n_knots": int(len(knots_br_arr)),
        "rt_range_bruker_oct2025_min": [round(float(knots_br_arr[0]), 3), round(float(knots_br_arr[-1]), 3)],
        "rt_range_dionex_v020_min": [round(float(knots_dx_arr[0]), 3), round(float(knots_dx_arr[-1]), 3)],
        "shift_min_range": [round(float(anchors["shift_min"].min()), 3), round(float(anchors["shift_min"].max()), 3)],
        "loo_med_abs_resid_min": round(float(np.median(loo_resids)), 4) if loo_resids else None,
        "loo_max_abs_resid_min": round(float(np.max(loo_resids)), 4) if loo_resids else None,
        "knots_bruker_oct2025": [round(x, 4) for x in knots_br_arr.tolist()],
        "knots_dionex_v020": [round(x, 4) for x in knots_dx_arr.tolist()],
        "anchors": anchors[
            ["series_key", "oligomer_n", "adduct", "isotope_tag", "obs_rt_min", "ag_rt_min", "dionex_rt_min", "shift_min", "c421_n_reps"]
        ].round(4).to_dict(orient="records"),
    }
    return map_fn, bridge_info


# ==============================================================================
# STAGE 2: EXTRACT ALL 73 AGILENT MS2 + 6 BRUKER MS2 FILES
# ==============================================================================
def extract_agilent_ms2_file(d_path, std_token, ce_token, rep_token, rt_mapper):
    t0 = time.perf_counter()
    inc_targets = parse_inclusion_list(str(d_path))
    skipped_typos = []
    valid_targets = []
    for t in inc_targets:
        typo_reason = is_known_typo(std_token, rep_token, t["target_mz"])
        if typo_reason:
            skipped_typos.append({
                "platform": "Agilent_6546_QTOF",
                "file": d_path.name,
                "std_token": std_token,
                "ce_token": ce_token,
                "rep_token": rep_token,
                "target_mz": round(t["target_mz"], 4),
                "sched_rt_min": t["sched_rt_min"],
                "reason": typo_reason,
            })
        else:
            valid_targets.append(t)

    # Pre-identify each valid target's true charge state (crucial for z=2/3/4 PPG M+1 isotope purity!)
    target_ident = []
    for t in valid_targets:
        if std_token == "ContStd-P770":
            target_ident.append(identify_p770_target(t["target_mz"], t["sched_rt_min"]))
        else:
            target_ident.append(identify_ppg_target(t["target_mz"], t["sched_rt_min"]))

    scan_buckets = {i: [] for i in range(len(valid_targets))}
    n_ms1, n_ms2 = 0, 0
    with AgilentReader(str(d_path)) as r:
        recs = r.get_scan_records(rt_min_lo=0.1, rt_min_hi=33.0)
        n_ms1 = sum(1 for x in recs if x["ms_level"] == 1)
        ms2_recs = [x for x in recs if x["ms_level"] == 2]
        n_ms2 = len(ms2_recs)
        parent_cache = {}
        for rec in ms2_recs:
            pmz = rec["prec_mz"]
            rt = rec["rt_min"]
            # Match to closest valid inclusion target
            best_ti = -1
            best_dm = 0.05
            for ti, t in enumerate(valid_targets):
                dm = abs(pmz - t["target_mz"])
                if dm < best_dm and abs(rt - t["sched_rt_min"]) <= (t["delta_rt_min"] + 0.35):
                    best_dm = dm
                    best_ti = ti
            if best_ti < 0:
                continue
            mzs, ints = r.get_centroid_spectrum(rec["scan_idx"])
            cent_bp = float(np.max(ints)) if len(ints) > 0 else 0.0
            pidx = rec["parent_ms1_idx"]
            if pidx >= 0:
                if pidx not in parent_cache:
                    parent_cache[pidx] = r.get_centroid_spectrum(pidx)
                ms1_mzs, ms1_ints = parent_cache[pidx]
                tz = target_ident[best_ti][2]
                ms1_int, purity = compute_ms1_context(
                    ms1_mzs, ms1_ints, valid_targets[best_ti]["target_mz"], iso_half=0.65, charge=tz
                )
            else:
                ms1_int, purity = 0.0, np.nan
            scan_buckets[best_ti].append({
                "rt": rt,
                "prec_mz": pmz,
                "mzs": mzs,
                "ints": ints,
                "cent_bp": cent_bp,
                "ms1_int": ms1_int,
                "purity": purity,
            })

    extracted = []
    for ti, t in enumerate(valid_targets):
        tmz = t["target_mz"]
        srt = t["sched_rt_min"]
        scans = scan_buckets[ti]
        peaks, meta = build_clean_consensus(scans, tmz, platform="Agilent")
        if not peaks:
            continue
        cmeta, adduct, z, itag, m0_mz, iso_mz = target_ident[ti]

        obs_rt = meta["obs_rt_min"]
        dionex_rt = round(rt_mapper.agilent_to_dionex(obs_rt), 3) if pd.notna(obs_rt) else round(rt_mapper.agilent_to_dionex(srt), 3)
        ppm_off = round((tmz - iso_mz) / iso_mz * 1e6, 2) if iso_mz > 0 else 0.0
        extracted.append({
            "platform": "Agilent_6546_QTOF",
            "analyzer_type": "Q-TOF",
            "acq_mode": "Targeted_CID",
            "source_file": d_path.name,
            "std_token": std_token,
            "polarity": "Pos",
            "collision_energy": ce_token,
            "rep_token": rep_token,
            "is_redo": ("Redo" in rep_token),
            "target_key": (std_token, ce_token, round(tmz, 3), round(srt, 1)),
            "chem_key": (cmeta["series_id"], cmeta["oligomer_n"], adduct, itag, ce_token),
            "chemical_name": cmeta["chemical_name"],
            "chemical_class": cmeta["chemical_class"],
            "series_id": cmeta["series_id"],
            "oligomer_n": int(cmeta["oligomer_n"]),
            "formula": cmeta["formula"],
            "exact_neutral_mass": cmeta["exact_neutral_mass"],
            "smiles": cmeta["smiles"],
            "inchikey": cmeta["inchikey"],
            "rdkit_validated": bool(cmeta["rdkit_validated"]),
            "rdkit_mass_err_mda": cmeta["rdkit_mass_err_mda"],
            "structure_ambiguity_note": cmeta["structure_ambiguity_note"],
            "adduct": adduct,
            "charge": int(z),
            "isotope_tag": itag,
            "theo_m0_mz": round(m0_mz, 5),
            "theo_prec_mz": round(iso_mz, 5),
            "obs_prec_mz": round(tmz, 5),
            "prec_offset_ppm": ppm_off,
            "sched_rt_min": round(srt, 3),
            "obs_rt_min": obs_rt,
            "dionex_rt_min": dionex_rt,
            "rt_cal_source": "agilent_lowess_v020",
            **meta,
            "peaks_json": json.dumps(peaks),
        })

    elapsed = time.perf_counter() - t0
    qc = {
        "platform": "Agilent_6546_QTOF",
        "folder": d_path.name,
        "std_token": std_token,
        "polarity": "Pos",
        "ms_type": "MS2",
        "ce_token": ce_token,
        "rep_token": rep_token,
        "n_ms1_scans": n_ms1,
        "n_ms2_scans": n_ms2,
        "n_targets": len(inc_targets),
        "n_extracted": len(extracted),
        "elapsed_sec": round(elapsed, 3),
        "status": "OK",
        "note": f"skipped_typos={len(skipped_typos)}" if skipped_typos else "",
    }
    return extracted, skipped_typos, qc


def extract_bruker_ms2_file(d_path, ce_token, rep_token, bruker_rt_bridge_fn):
    t0 = time.perf_counter()
    inc_targets = load_bruker_inclusion_list(d_path)
    skipped_typos = []
    valid_targets = []
    for t in inc_targets:
        typo_reason = is_known_typo("Siloxane-PDMS", rep_token, t["target_mz"])
        if typo_reason:
            skipped_typos.append({
                "platform": "Bruker_maXisII",
                "file": d_path.name,
                "std_token": "Siloxane-PDMS",
                "ce_token": ce_token,
                "rep_token": rep_token,
                "target_mz": round(t["target_mz"], 4),
                "sched_rt_min": round(t["sched_rt_min"], 3),
                "reason": typo_reason,
            })
        else:
            valid_targets.append(t)

    scan_buckets = {i: [] for i in range(len(valid_targets))}
    n_ms1, n_ms2 = 0, 0
    with BafReader(str(d_path)) as r:
        rows_tbl, steps = r.get_spectra_table()
        by_id = {row[0]: row for row in rows_tbl}
        n_ms1 = sum(1 for row in rows_tbl if row[2] == 1)
        ms2_rows = [row for row in rows_tbl if row[2] == 2]
        n_ms2 = len(ms2_rows)
        parent_cache = {}
        for sid, rt_s, ak, parent, lmz, lint, pmz_id, pint_id in ms2_rows:
            rt = rt_s / 60.0
            pmz = float(steps.get(sid, 0.0))
            if pmz <= 0:
                continue
            best_ti = -1
            best_dm = 0.06
            for ti, t in enumerate(valid_targets):
                dm = abs(pmz - t["target_mz"])
                if dm < best_dm and abs(rt - t["sched_rt_min"]) <= (t["delta_rt_min"] + 0.35):
                    best_dm = dm
                    best_ti = ti
            if best_ti < 0:
                continue
            mzs = r.read_double(lmz)
            ints = r.read_float(lint)
            cent_bp = float(np.max(ints)) if len(ints) > 0 else 0.0
            if parent in by_id:
                if parent not in parent_cache:
                    pr = by_id[parent]
                    parent_cache[parent] = (r.read_double(pr[4]), r.read_float(pr[5]))
                ms1_mzs, ms1_ints = parent_cache[parent]
                ms1_int, purity = compute_ms1_context(ms1_mzs, ms1_ints, valid_targets[best_ti]["target_mz"], iso_half=0.65)
            else:
                ms1_int, purity = 0.0, np.nan
            scan_buckets[best_ti].append({
                "rt": rt,
                "prec_mz": pmz,
                "mzs": mzs,
                "ints": ints,
                "cent_bp": cent_bp,
                "ms1_int": ms1_int,
                "purity": purity,
            })

    extracted = []
    for ti, t in enumerate(valid_targets):
        tmz = t["target_mz"]
        srt = t["sched_rt_min"]
        scans = scan_buckets[ti]
        peaks, meta = build_clean_consensus(scans, tmz, platform="Bruker")
        if not peaks:
            continue
        cmeta, adduct, z, itag, m0_mz, iso_mz = identify_bruker_pdms_target(tmz, rep_token)
        obs_rt = meta["obs_rt_min"]
        dionex_rt = round(bruker_rt_bridge_fn(obs_rt), 3) if pd.notna(obs_rt) else round(bruker_rt_bridge_fn(srt), 3)
        ppm_off = round((tmz - iso_mz) / iso_mz * 1e6, 2) if iso_mz > 0 else 0.0
        extracted.append({
            "platform": "Bruker_maXisII",
            "analyzer_type": "Q-TOF",
            "acq_mode": "Targeted_CID",
            "source_file": d_path.name,
            "std_token": "Siloxane-PDMS",
            "polarity": "Pos",
            "collision_energy": ce_token,
            "rep_token": rep_token,
            "is_redo": False,
            "target_key": ("Siloxane-PDMS", ce_token, round(tmz, 3), round(srt, 1)),
            "chem_key": (cmeta["series_id"], cmeta["oligomer_n"], adduct, itag, ce_token),
            "chemical_name": cmeta["chemical_name"],
            "chemical_class": cmeta["chemical_class"],
            "series_id": cmeta["series_id"],
            "oligomer_n": int(cmeta["oligomer_n"]),
            "formula": cmeta["formula"],
            "exact_neutral_mass": cmeta["exact_neutral_mass"],
            "smiles": cmeta["smiles"],
            "inchikey": cmeta["inchikey"],
            "rdkit_validated": bool(cmeta["rdkit_validated"]),
            "rdkit_mass_err_mda": cmeta["rdkit_mass_err_mda"],
            "structure_ambiguity_note": cmeta["structure_ambiguity_note"],
            "adduct": adduct,
            "charge": int(z),
            "isotope_tag": itag,
            "theo_m0_mz": round(m0_mz, 5),
            "theo_prec_mz": round(iso_mz, 5),
            "obs_prec_mz": round(tmz, 5),
            "prec_offset_ppm": ppm_off,
            "sched_rt_min": round(srt, 3),
            "obs_rt_min": obs_rt,
            "dionex_rt_min": dionex_rt,
            "rt_cal_source": "bruker_oct2025_via_contstd421_bridge",
            **meta,
            "peaks_json": json.dumps(peaks),
        })

    elapsed = time.perf_counter() - t0
    qc = {
        "platform": "Bruker_maXisII",
        "folder": d_path.name,
        "std_token": "Siloxane-PDMS",
        "polarity": "Pos",
        "ms_type": "MS2",
        "ce_token": ce_token,
        "rep_token": rep_token,
        "n_ms1_scans": n_ms1,
        "n_ms2_scans": n_ms2,
        "n_targets": len(inc_targets),
        "n_extracted": len(extracted),
        "elapsed_sec": round(elapsed, 3),
        "status": "OK",
        "note": f"skipped_typos={len(skipped_typos)}" if skipped_typos else "",
    }
    return extracted, skipped_typos, qc


def deduplicate_standard_spectra(all_recs):
    """
    Deduplicate:
      1) PPG-P0071 CID40 -Redo vs original bins (prefer -Redo if A_High or higher SNR/BP).
      2) PPG-P0071 CID60 B05==B06 duplicate inclusion list (keep higher SNR/BP).
      3) Any identical (series_id, oligomer_n, adduct, isotope_tag, collision_energy) duplicates
         (e.g., PPG_dehyd(12) 714.536 targeted in both B09@4.05m and B14@4.24m).
    """
    tier_rank = {"A_High": 4, "B1_Chimeric": 3, "B2_LowFrag": 2, "C_LowSignal": 1, "D_NoMS2": 0}
    buckets = defaultdict(list)
    for rec in all_recs:
        buckets[rec["chem_key"]].append(rec)

    deduped = []
    dedup_log = []
    for ck, grp in sorted(buckets.items(), key=lambda x: (x[0][0], x[0][1], x[0][2], x[0][4])):
        if len(grp) == 1:
            deduped.append(grp[0])
            continue
        # Rank candidates: tier_rank, is_redo, snr, max_ms2_bp
        grp_sorted = sorted(
            grp,
            key=lambda x: (
                tier_rank.get(x["quality_tier"], 0),
                1 if x["is_redo"] else 0,
                float(x["ms2_snr"]) if pd.notna(x["ms2_snr"]) else 0.0,
                float(x["max_ms2_bp"]) if pd.notna(x["max_ms2_bp"]) else 0.0,
            ),
            reverse=True,
        )
        winner = grp_sorted[0]
        deduped.append(winner)
        for loser in grp_sorted[1:]:
            dedup_log.append({
                "chem_key": str(ck),
                "kept_file": winner["source_file"],
                "kept_tier": winner["quality_tier"],
                "kept_snr": winner["ms2_snr"],
                "kept_bp": winner["max_ms2_bp"],
                "dropped_file": loser["source_file"],
                "dropped_tier": loser["quality_tier"],
                "dropped_snr": loser["ms2_snr"],
                "dropped_bp": loser["max_ms2_bp"],
            })

    # Assign clean deterministic spectrum IDs: LCAT_STD_L1_0001..
    for idx, rec in enumerate(deduped, start=1):
        rec["std_spectrum_id"] = f"LCAT_STD_L1_{idx:04d}"
    return deduped, dedup_log


# ==============================================================================
# STAGE 3: ZERO-NAN MSP EXPORTER (v0.2.0 / MATCHMS / PYTEOMICS COMPATIBLE)
# ==============================================================================
def write_level1_standards_msp(spec_df, msp_path):
    n_written = 0
    with open(msp_path, "w", encoding="utf-8") as f:
        for _, s in spec_df.iterrows():
            peaks = json.loads(s["peaks_json"])
            if not peaks:
                continue
            sid = clean_str(s["std_spectrum_id"])
            cname = clean_str(s["chemical_name"])
            adduct = clean_str(s["adduct"])
            iso_tag = clean_str(s["isotope_tag"])
            ce = clean_str(s["collision_energy"])
            name_line = f"{sid} | {cname} | {adduct}" + (f" ({iso_tag})" if iso_tag != "M0" else "") + f" | {ce}"
            name_line = re.sub(r"[\r\n]+", " ", name_line).strip()

            pmz = float(s["obs_prec_mz"])
            drt = float(s["dionex_rt_min"])
            ort = float(s["obs_rt_min"]) if pd.notna(s["obs_rt_min"]) else drt
            formula = clean_str(s["formula"])
            smiles = clean_str(s["smiles"])
            inchikey = clean_str(s["inchikey"])
            inst = clean_str(s["platform"])
            inst_type = clean_str(s["analyzer_type"])
            acq = clean_str(s["acq_mode"])
            pol_full = "Positive" if clean_str(s["polarity"]) == "Pos" else "Negative"
            z = int(s["charge"])

            kv = [
                ("STD_SPEC_ID", sid),
                ("VERSION", "v0.3.0-L1-standards"),
                ("SCHYMANSKI_LEVEL", "Level_1_Authentic_Standard"),
                ("SERIES_ID", clean_str(s["series_id"])),
                ("CHEMICAL_CLASS", clean_str(s["chemical_class"])),
                ("ISOTOPE_TAG", iso_tag),
                ("THEO_M0_MZ", f"{float(s['theo_m0_mz']):.5f}"),
                ("THEO_PREC_MZ", f"{float(s['theo_prec_mz']):.5f}"),
                ("PREC_OFFSET_PPM", f"{float(s['prec_offset_ppm']):+.2f}"),
                ("CHARGE", str(z)),
                ("OBS_RT_MIN", f"{ort:.3f}"),
                ("DIONEX_RT_MIN", f"{drt:.3f}"),
                ("RT_CAL_SOURCE", clean_str(s["rt_cal_source"])),
                ("QUALITY_TIER", clean_str(s["quality_tier"])),
                ("MS2_SNR", f"{float(s['ms2_snr']):.2f}"),
                ("MAX_MS2_BP", f"{float(s['max_ms2_bp']):.1f}"),
                ("ACQ_MODE", acq),
                ("SOURCE_FILE", clean_str(s["source_file"])),
            ]
            if pd.notna(s["precursor_purity"]):
                kv.append(("PRECURSOR_PURITY", f"{float(s['precursor_purity']):.3f}"))
            if clean_str(s["structure_ambiguity_note"]):
                kv.append(("AMBIGUITY_NOTE", clean_str(s["structure_ambiguity_note"]).replace(";", ",")))

            comment = "; ".join(f"{k}={v}" for k, v in kv)

            lines = [
                f"NAME: {name_line}",
                f"PRECURSORMZ: {pmz:.5f}",
                f"PRECURSORTYPE: {adduct}",
            ]
            if formula:
                lines.append(f"FORMULA: {formula}")
            if smiles:
                lines.append(f"SMILES: {smiles}")
            if inchikey:
                lines.append(f"INCHIKEY: {inchikey}")
            lines.extend([
                f"RETENTIONTIME: {drt:.3f}",
                f"IONMODE: {pol_full}",
                f"INSTRUMENT: {inst}",
                f"INSTRUMENTTYPE: {inst_type}",
                f"COLLISIONENERGY: {ce}",
                f"COMMENT: {comment}",
                f"Num Peaks: {len(peaks)}",
            ])
            for m, iv in peaks:
                lines.append(f"{m:.5f} {iv:.3f}")
            f.write("\n".join(lines) + "\n\n")
            n_written += 1
    return n_written


# ==============================================================================
# STAGE 4: STRICT v0.2.0 LEVEL 1 MATCHING & NEGATIVE DISPROOF AUDIT
# ==============================================================================
def run_v020_level1_matching(spec_df, ms1_df, bruker_rt_bridge_fn):
    """
    Strictly read-only match against ref_db/lipid_cat_v0.2.0.sqlite:
      (a) Strict_Level1: Direct std MS2 + exact mass (<=10 ppm) + calibrated |dRT| <= 0.40m + MS2 cos50/cos85
          (plus Cyclic PDMS same-series homologues & Dicyclohexylamine ContStd-421 MS1+RT + diagnostic MS2).
      (b) Std_MS1RT_DiagMS2: Linear (L7-L19) & Me-capped (MDnM) PDMS matched via standard MS1+RT (<=10 ppm,
          |dRT| <= 0.40m) + >=2 diagnostic siloxane MS2 ions (honest caveat: oil std MS1+RT without dedicated linear std MS2).
      (c) Negative_Disproof: Paper P0072 PPG(12) disproof, P0071 PPG(6) flag, and C_n E_n vs PPG isomer traps.
    """
    uri = "file:" + str(V020_SQLITE).replace("\\", "/") + "?mode=ro"
    con = sqlite3.connect(uri, uri=True)
    cur = con.cursor()

    feats = cur.execute("""
        SELECT f.feature_id, f.compound_id, f.polarity, f.canonical_mz, f.canonical_rt_dionex_min,
               f.quality_grade, f.library_role, f.containers_list, f.n_containers,
               f.paper_id, f.recommended_action,
               c.annotation_level, c.chemical_class, c.structural_name
        FROM features f JOIN compounds c ON f.compound_id = c.compound_id
    """).fetchall()

    # Load all non-C_LowSignal spectra per feature (keep C_LowSignal only as fallback for reporting)
    srows = cur.execute("""
        SELECT spectrum_id, feature_id, instrument, collision_energy, quality_tier,
               spec_quality, precursor_purity, peaks_json
        FROM spectra
    """).fetchall()
    con.close()

    fspecs = defaultdict(list)
    for sp in srows:
        pks = json.loads(sp[7]) if sp[7] else []
        fspecs[sp[1]].append({
            "spectrum_id": sp[0],
            "instrument": sp[2],
            "collision_energy": sp[3],
            "quality_tier": sp[4],
            "spec_quality": sp[5],
            "precursor_purity": sp[6],
            "peaks": pks,
        })

    # Verified exact-mass siloxane & Orbitrap-HCD hydrated/trimethylsiloxy diagnostic fragments
    SI_DIAG = [
        73.0468,   # SiMe3+ (C3H9Si+)
        147.0656,  # Me3Si-O-SiMe2+ (C5H15OSi2+)
        149.0449,  # HO-SiMe2-O-SiMe2+ (C4H13O2Si2+)
        167.0554,  # HO-SiMe2-O-SiMe2-OH + H+ (C4H15O3Si2+)
        207.0324,  # D3-Me+ (C5H15O3Si3+)
        221.0844,  # Me3Si-(OSiMe2)2+ (C7H21O2Si3+)
        225.0429,  # D3-Me + H2O (C5H17O4Si3+, Orbitrap HCD)
        239.0950,  # Me3Si-(OSiMe2)2 + H2O (C7H23O3Si3+, Orbitrap HCD)
        281.0511,  # D4-Me+ (C7H21O4Si4+)
        295.1032,  # Me3Si-(OSiMe2)3+ (C9H27O3Si4+)
        299.0617,  # D4-Me + H2O (C7H23O5Si4+, Orbitrap HCD)
        341.0179,  # C7H21O6Si5+
        355.0699,  # D5-Me+ (C9H27O5Si5+)
        359.0285,  # 341 + H2O (C7H23O7Si5+, Orbitrap HCD)
        369.1220,  # Me3Si-(OSiMe2)4+ (C11H33O4Si5+)
        429.0887,  # D6-Me+ (C11H33O6Si6+)
    ]

    def count_diag(fid, ions, tol=0.012):
        best_n = 0
        for sp in fspecs.get(fid, []):
            if sp["quality_tier"] == "C_LowSignal":
                continue
            n_hit = sum(1 for t in ions if any(abs(m - t) <= tol and iv >= 3.0 for m, iv in sp["peaks"]))
            if n_hit > best_n:
                best_n = n_hit
        return best_n

    def best_ms2_cos_against_pool(fid, pmz, std_pool, prefer_ahigh=True):
        usable = [s for s in fspecs.get(fid, []) if s["quality_tier"] != "C_LowSignal" and s["peaks"]]
        if prefer_ahigh:
            ahigh = [s for s in usable if s["quality_tier"] == "A_High"]
            if ahigh:
                usable = ahigh
        best = (-1.0, np.nan, np.nan, 0, 0, "", "", "")
        for fsp in usable:
            for ssp in std_pool:
                spks = ssp["peaks"]
                c50, nm50, _, _ = cosine_noprec(fsp["peaks"], spks, pmz, min_mz=50.0)
                c85, nm85, _, _ = cosine_noprec(fsp["peaks"], spks, pmz, min_mz=85.0)
                # Guard against 1-peak noise coincidence: require >=2 matched peaks to outrank 0.0
                sc50 = float(c50) if (pd.notna(c50) and nm50 >= 2) else 0.0
                sc85 = float(c85) if (pd.notna(c85) and nm85 >= 2) else 0.0
                sc = max(sc50, sc85)
                if sc > best[0] or (sc == best[0] and max(nm50, nm85) > max(best[3], best[4])):
                    best = (sc, c50, c85, nm50, nm85, ssp["std_spectrum_id"], ssp["collision_energy"], fsp["spectrum_id"])
        return best

    # Pre-parse standard spectra for fast matching
    std_ms2_list = []
    for _, s in spec_df.iterrows():
        std_ms2_list.append({
            "std_spectrum_id": s["std_spectrum_id"],
            "series_id": s["series_id"],
            "oligomer_n": int(s["oligomer_n"]),
            "chemical_name": s["chemical_name"],
            "chemical_class": s["chemical_class"],
            "formula": s["formula"],
            "smiles": s["smiles"],
            "inchikey": s["inchikey"],
            "adduct": s["adduct"],
            "isotope_tag": s["isotope_tag"],
            "obs_prec_mz": float(s["obs_prec_mz"]),
            "theo_prec_mz": float(s["theo_prec_mz"]),
            "theo_m0_mz": float(s["theo_m0_mz"]),
            "obs_rt_min": float(s["obs_rt_min"]),
            "dionex_rt_min": float(s["dionex_rt_min"]),
            "collision_energy": s["collision_energy"],
            "quality_tier": s["quality_tier"],
            "peaks": json.loads(s["peaks_json"]),
        })

    cyclic_std_ms2 = [x for x in std_ms2_list if x["series_id"] == "STD_PDMS_CYCLIC"]
    ppg_std_ms2 = [x for x in std_ms2_list if x["series_id"] == "STD_PPG_DIOL"]

    # Build RT-calibrated MS1 standard reference table (collapse replicates cleanly)
    # Prefer Agilent ContStd-421 dionex_rt when available (direct Agilent LOWESS); else Bruker bridged dionex_rt!
    ms1_ref = {}
    for _, row in ms1_df.iterrows():
        if pd.isna(row["dionex_rt_min"]):
            continue
        key = (row["polarity"], row["series_key"], int(row["oligomer_n"]), row["adduct"], row["isotope_tag"])
        is_ag = 1 if row["platform"] == "Agilent_6546_QTOF" else 0
        prev = ms1_ref.get(key)
        if prev is None or (is_ag, float(row["apex_int"])) > (prev["_is_ag"], prev["apex_int"]):
            ms1_ref[key] = {
                "_is_ag": is_ag,
                "polarity": row["polarity"],
                "series_key": row["series_key"],
                "oligomer_n": int(row["oligomer_n"]),
                "chemical_name": row["chemical_name"],
                "chemical_class": row["chemical_class"],
                "formula": row["formula"],
                "smiles": row["smiles"],
                "inchikey": row["inchikey"],
                "adduct": row["adduct"],
                "isotope_tag": row["isotope_tag"],
                "theo_probe_mz": float(row["theo_probe_mz"]),
                "theo_m0_mz": float(row["theo_m0_mz"]),
                "obs_rt_min": float(row["obs_rt_min"]),
                "dionex_rt_min": float(row["dionex_rt_min"]),
                "rt_cal_source": row["rt_cal_source"],
                "source_file": row["source_file"],
                "apex_int": float(row["apex_int"]),
            }

    matches = []
    matched_fids = set()

    # ------------------------------------------------------------------
    # (A) STRICT LEVEL 1: Direct Standard MS2 + <=10 ppm + |dRT| <= 0.40m (and also log 0.40-0.80m near-RT Cyclic PDMS!)
    # ------------------------------------------------------------------
    for f in feats:
        fid, cid, pol, fmz, frt, grade, role, conts, ncont, pid, act, ann_lvl, ccls, sname = f
        if pol != "Pos":
            continue
        # Find exact-mass (<=10 ppm) standard MS2 candidates (matching either theo_prec_mz or theo_m0_mz for M+1/M+2 PDMS!)
        cands = []
        for ssp in std_ms2_list:
            ppm_obs = abs(fmz - ssp["theo_prec_mz"]) / ssp["theo_prec_mz"] * 1e6
            ppm_m0 = abs(fmz - ssp["theo_m0_mz"]) / ssp["theo_m0_mz"] * 1e6
            ppm = min(ppm_obs, ppm_m0)
            matched_iso = ssp["isotope_tag"] if ppm_obs <= ppm_m0 else "M0_of_targeted_isotopologue"
            if ppm <= 10.0:
                drt = abs(frt - ssp["dionex_rt_min"])
                if drt <= 0.40:
                    cands.append((ppm, drt, matched_iso, ssp))
        if not cands:
            continue

        # Evaluate MS2 cosine across all matching CEs for this feature
        best_sc, c50, c85, nm50, nm85, best_sid, best_ce, best_fsp = best_ms2_cos_against_pool(
            fid, fmz, [x[3] for x in cands]
        )
        # Pick best representative candidate (prefer matching best_sid)
        rep_cand = next((x for x in cands if x[3]["std_spectrum_id"] == best_sid), sorted(cands, key=lambda x: (x[1], x[0]))[0])
        ppm, drt, matched_iso, ssp = rep_cand

        # Require real MS2 agreement (max(cos50, cos85) >= 0.50 with >=2 matched fragments) OR for Grade D / low-frag mark explicitly!
        max_cos = max([v for v in (c50, c85) if pd.notna(v)], default=np.nan)
        max_nm = max(nm50, nm85)
        n_si = count_diag(fid, SI_DIAG) if "PDMS" in ssp["series_id"] else 0

        if role != "CANDIDATE_MS1_POOL" and pd.notna(max_cos) and max_cos >= 0.50 and max_nm >= 2:
            mcat = "Strict_Level1_DirectStdMS2"
            schy = "Level 1"
            note = f"Direct authentic standard MS2 + exact mass ({ppm:.2f} ppm) + calibrated RT (|dRT|={drt:.3f}m); matched {matched_iso}"
        elif "PDMS" in ssp["series_id"] and role != "CANDIDATE_MS1_POOL" and n_si >= 2:
            # e.g., B2_LowFrag ACN adduct or Exploris vs Bruker CE difference where Si fragments clearly match
            mcat = "Strict_Level1_DirectStdMS2" if (pd.notna(max_cos) and max_cos >= 0.30) else "Std_MS1RT_DiagMS2"
            schy = "Level 1" if mcat == "Strict_Level1_DirectStdMS2" else "Level 2a/1-MS1RT"
            note = f"Cyclic PDMS exact target ({matched_iso}, {ppm:.2f} ppm, |dRT|={drt:.3f}m, {n_si} Si diag ions; cos50={c50}, cos85={c85})"
        elif role == "CANDIDATE_MS1_POOL":
            mcat = "Std_MS1RT_GradeD"
            schy = "Level 2b/MS1-RT"
            note = f"Grade D MS1-only feature matching authentic standard target ({ppm:.2f} ppm, |dRT|={drt:.3f}m)"
        else:
            # Skip non-matching MS2 coincidences (e.g. different isomer at same m/z & RT)
            continue

        matched_fids.add(fid)
        matches.append({
            "match_category": mcat,
            "schymanski_level": schy,
            "feature_id": fid,
            "compound_id": cid,
            "polarity": pol,
            "v020_mz": round(fmz, 5),
            "v020_rt_dionex_min": round(frt, 3),
            "v020_grade": grade,
            "v020_role": role,
            "v020_containers": conts,
            "v020_n_containers": ncont,
            "v020_paper_id": clean_str(pid),
            "v020_existing_name": clean_str(sname),
            "std_match_source": best_sid or ssp["std_spectrum_id"],
            "std_ce": best_ce or ssp["collision_energy"],
            "std_chemical_name": ssp["chemical_name"],
            "std_chemical_class": ssp["chemical_class"],
            "std_formula": ssp["formula"],
            "std_smiles": ssp["smiles"],
            "std_inchikey": ssp["inchikey"],
            "std_adduct": ssp["adduct"],
            "std_isotope_tag": matched_iso,
            "std_theo_mz": round(ssp["theo_prec_mz"] if matched_iso == ssp["isotope_tag"] else ssp["theo_m0_mz"], 5),
            "ppm_err": round(ppm, 2),
            "std_obs_rt_min": round(ssp["obs_rt_min"], 3),
            "std_dionex_rt_min": round(ssp["dionex_rt_min"], 3),
            "abs_drt_min": round(drt, 3),
            "v020_best_spec_id": best_fsp,
            "ms2_cos50": round(float(c50), 4) if pd.notna(c50) else np.nan,
            "ms2_cos85": round(float(c85), 4) if pd.notna(c85) else np.nan,
            "ms2_n_matched": int(max_nm),
            "n_diag_ions": int(n_si),
            "evidence_note": note,
        })

    # ------------------------------------------------------------------
    # (B) RT-CALIBRATED MS1 STANDARDS + DIAGNOSTIC MS2
    #     Covers:
    #       - Cyclic PDMS D5..D24 adducts/homologues in Bruker MS1 (with Cyclic PDMS MS2 family cosine!)
    #       - Linear PDMS L7..L19 in Agilent ContStd-421 & Bruker MS1 (HONEST CAVEAT: no linear std MS2!)
    #       - Me-capped PDMS MDnM in Bruker MS1 (HONEST CAVEAT: no Me-capped std MS2!)
    #       - Dicyclohexylamine LCAT_E_POS_0627 (ContStd-421 MS1+RT + diagnostic 100.112/83.087 MS2!)
    #       - Triton X-100 n=1..20 (if any appear in MS1 standard!)
    # ------------------------------------------------------------------
    ms1_ref_list = list(ms1_ref.values())
    for f in feats:
        fid, cid, pol, fmz, frt, grade, role, conts, ncont, pid, act, ann_lvl, ccls, sname = f
        if fid in matched_fids:
            continue
        best_m = None
        for mr in ms1_ref_list:
            if mr["polarity"] != pol:
                continue
            ppm = abs(fmz - mr["theo_probe_mz"]) / mr["theo_probe_mz"] * 1e6
            if ppm > 10.0:
                continue
            drt = abs(frt - mr["dionex_rt_min"])
            if drt > 0.40:
                continue
            # Prefer exact M0, Cyclic > Linear > MeCapped when tied (note: RT separates them cleanly!)
            prio = (drt, ppm)
            if best_m is None or prio < best_m[0]:
                best_m = (prio, ppm, drt, mr)
        if best_m is None:
            continue
        _, ppm, drt, mr = best_m
        s_key = mr["series_key"]

        if s_key == "Dicyclohexylamine":
            # Verify diagnostic fragments 100.112 (cyclohexylamine) & 83.086 (cyclohexyl+)
            n_dcha = count_diag(fid, [100.1121, 83.0855], tol=0.012)
            if role != "CANDIDATE_MS1_POOL" and n_dcha >= 2:
                matched_fids.add(fid)
                best_fsp = fspecs[fid][0]["spectrum_id"] if fspecs.get(fid) else ""
                matches.append({
                    "match_category": "Strict_Level1_StdMS1RT_DiagMS2",
                    "schymanski_level": "Level 1 (MS1+RT std; confirm MS2 vs MassBank)",
                    "feature_id": fid,
                    "compound_id": cid,
                    "polarity": pol,
                    "v020_mz": round(fmz, 5),
                    "v020_rt_dionex_min": round(frt, 3),
                    "v020_grade": grade,
                    "v020_role": role,
                    "v020_containers": conts,
                    "v020_n_containers": ncont,
                    "v020_paper_id": clean_str(pid),
                    "v020_existing_name": clean_str(sname),
                    "std_match_source": mr["source_file"],
                    "std_ce": "MS1_Only",
                    "std_chemical_name": mr["chemical_name"],
                    "std_chemical_class": mr["chemical_class"],
                    "std_formula": mr["formula"],
                    "std_smiles": mr["smiles"],
                    "std_inchikey": mr["inchikey"],
                    "std_adduct": mr["adduct"],
                    "std_isotope_tag": mr["isotope_tag"],
                    "std_theo_mz": round(mr["theo_probe_mz"], 5),
                    "ppm_err": round(ppm, 2),
                    "std_obs_rt_min": round(mr["obs_rt_min"], 3),
                    "std_dionex_rt_min": round(mr["dionex_rt_min"], 3),
                    "abs_drt_min": round(drt, 3),
                    "v020_best_spec_id": best_fsp,
                    "ms2_cos50": np.nan,
                    "ms2_cos85": np.nan,
                    "ms2_n_matched": 0,
                    "n_diag_ions": int(n_dcha),
                    "evidence_note": f"ContStd-421 authentic MS1+RT match (FC=204x vs blank, {ppm:.2f} ppm, |dRT|={drt:.3f}m) + textbook C6H10/NH3 cleavage (100.112/83.087); no MS2 acquired in ContStd-421",
                })
        elif s_key in ("Cyclic_PDMS", "Linear_PDMS", "MeCapped_PDMS"):
            n_si = count_diag(fid, SI_DIAG)
            if role != "CANDIDATE_MS1_POOL":
                if n_si < 2:
                    continue
                # Compute family MS2 cosine against Cyclic PDMS standard MS2 library for reference
                best_sc, c50, c85, nm50, nm85, best_sid, best_ce, best_fsp = best_ms2_cos_against_pool(
                    fid, fmz, cyclic_std_ms2
                )
                max_nm = max(nm50, nm85)
                if s_key == "Cyclic_PDMS":
                    mcat = "Strict_Level1_SameSeries_StdMS1RT_SharedStdMS2"
                    schy = "Level 1"
                    note = f"Cyclic PDMS {mr['adduct']} verified by authentic PDMS MS1+bridged RT ({ppm:.2f} ppm, |dRT|={drt:.3f}m) + shared cyclic siloxane MS2 ({n_si} Si ions, family cos={round(best_sc,3)})"
                else:
                    mcat = "Std_MS1RT_DiagMS2"
                    schy = "Level 2a/1-MS1RT"
                    note = (
                        f"{s_key.replace('_', ' ')} confirmed by authentic PDMS oil MS1+calibrated RT "
                        f"({mr['rt_cal_source']}, {ppm:.2f} ppm, |dRT|={drt:.3f}m) + {n_si} diagnostic Si MS2 ions "
                        f"(honest caveat: dedicated {s_key.lower()} std MS2 not acquired; cyclic std family cos={round(best_sc,3)})"
                    )
            else:
                mcat = "Std_MS1RT_GradeD"
                schy = "Level 2b/MS1-RT"
                c50, c85, max_nm, best_sid, best_ce, best_fsp = np.nan, np.nan, 0, "", "MS1_Only", ""
                note = f"Grade D MS1-only feature matching authentic {s_key} MS1+RT ({ppm:.2f} ppm, |dRT|={drt:.3f}m)"

            matched_fids.add(fid)
            matches.append({
                "match_category": mcat,
                "schymanski_level": schy,
                "feature_id": fid,
                "compound_id": cid,
                "polarity": pol,
                "v020_mz": round(fmz, 5),
                "v020_rt_dionex_min": round(frt, 3),
                "v020_grade": grade,
                "v020_role": role,
                "v020_containers": conts,
                "v020_n_containers": ncont,
                "v020_paper_id": clean_str(pid),
                "v020_existing_name": clean_str(sname),
                "std_match_source": mr["source_file"] if not best_sid else f"{mr['source_file']}+{best_sid}",
                "std_ce": best_ce or "MS1_Only",
                "std_chemical_name": mr["chemical_name"],
                "std_chemical_class": mr["chemical_class"],
                "std_formula": mr["formula"],
                "std_smiles": mr["smiles"],
                "std_inchikey": mr["inchikey"],
                "std_adduct": mr["adduct"],
                "std_isotope_tag": mr["isotope_tag"],
                "std_theo_mz": round(mr["theo_probe_mz"], 5),
                "ppm_err": round(ppm, 2),
                "std_obs_rt_min": round(mr["obs_rt_min"], 3),
                "std_dionex_rt_min": round(mr["dionex_rt_min"], 3),
                "abs_drt_min": round(drt, 3),
                "v020_best_spec_id": best_fsp,
                "ms2_cos50": round(float(c50), 4) if pd.notna(c50) else np.nan,
                "ms2_cos85": round(float(c85), 4) if pd.notna(c85) else np.nan,
                "ms2_n_matched": int(max_nm),
                "n_diag_ions": int(n_si),
                "evidence_note": note,
            })
        elif s_key in ("Triton_X100", "DiOctPh_EO"):
            n_tri = count_diag(fid, [121.0648, 233.1900, 277.2162, 89.0597, 133.0859])
            if role != "CANDIDATE_MS1_POOL" and n_tri >= 1:
                matched_fids.add(fid)
                best_fsp = fspecs[fid][0]["spectrum_id"] if fspecs.get(fid) else ""
                matches.append({
                    "match_category": "Std_MS1RT_DiagMS2",
                    "schymanski_level": "Level 2a/1-MS1RT",
                    "feature_id": fid,
                    "compound_id": cid,
                    "polarity": pol,
                    "v020_mz": round(fmz, 5),
                    "v020_rt_dionex_min": round(frt, 3),
                    "v020_grade": grade,
                    "v020_role": role,
                    "v020_containers": conts,
                    "v020_n_containers": ncont,
                    "v020_paper_id": clean_str(pid),
                    "v020_existing_name": clean_str(sname),
                    "std_match_source": mr["source_file"],
                    "std_ce": "MS1_Only",
                    "std_chemical_name": mr["chemical_name"],
                    "std_chemical_class": mr["chemical_class"],
                    "std_formula": mr["formula"],
                    "std_smiles": mr["smiles"],
                    "std_inchikey": mr["inchikey"],
                    "std_adduct": mr["adduct"],
                    "std_isotope_tag": mr["isotope_tag"],
                    "std_theo_mz": round(mr["theo_probe_mz"], 5),
                    "ppm_err": round(ppm, 2),
                    "std_obs_rt_min": round(mr["obs_rt_min"], 3),
                    "std_dionex_rt_min": round(mr["dionex_rt_min"], 3),
                    "abs_drt_min": round(drt, 3),
                    "v020_best_spec_id": best_fsp,
                    "ms2_cos50": np.nan,
                    "ms2_cos85": np.nan,
                    "ms2_n_matched": 0,
                    "n_diag_ions": int(n_tri),
                    "evidence_note": f"Triton MS1+RT match ({ppm:.2f} ppm, |dRT|={drt:.3f}m) + {n_tri} OctPh/EO diag ions (monomer n=1 below P770 MS2 inclusion range n=3..17)",
                })

    # ------------------------------------------------------------------
    # (C) NEGATIVE DISPROOFS (Empirically Falsifying Paper P0072 / Flagging P0071 / C_n E_n vs PPG Isomers)
    # ------------------------------------------------------------------
    # Find authentic PPG(6) & PPG(12) & PPG(16) & PPG(18) RTs from extracted standards
    def lookup_ppg_rt_ms1_or_ms2(n_target):
        # First check PPG-P0071 MS2 targets for PPG_diol(n_target)
        sub_ms2 = [x for x in ppg_std_ms2 if x["oligomer_n"] == n_target]
        if sub_ms2:
            return sub_ms2[0]["obs_rt_min"], sub_ms2[0]["dionex_rt_min"], sub_ms2[0]["std_spectrum_id"], sub_ms2
        # Else check Pos_PPG-250Kdil_MS1
        sub_ms1 = [
            mr for mr in ms1_ref_list
            if mr["polarity"] == "Pos" and mr["series_key"] == "PPG_diol" and mr["oligomer_n"] == n_target
        ]
        if sub_ms1:
            sub_ms1.sort(key=lambda x: -x["apex_int"])
            return sub_ms1[0]["obs_rt_min"], sub_ms1[0]["dionex_rt_min"], sub_ms1[0]["source_file"], []
        # Fallback: PPG(8) earliest MS2 RT
        return np.nan, np.nan, "Pos_PPG-250Kdil_MS1", []

    feat_by_id = {f[0]: f for f in feats}
    disproof_specs = [
        ("LCAT_E_POS_0107", 12, "[M+Na]+", "Paper_P0072_PPG12_Disproof"),
        ("LCAT_E_POS_0106", 6, "[M+K]+", "Paper_P0071_PPG6_Flag"),
        ("LCAT_E_POS_0053", 18, "[M+NH4]+", "Isomer_Trap_C18E18_vs_PPG18"),
        ("LCAT_E_POS_0052", 18, "[M+2NH4]2+", "Isomer_Trap_C18E18_2plus_vs_PPG18"),
        ("LCAT_MC_POS_4608", 18, "[M+NH4]+", "Isomer_Trap_C18E18_Fisher_vs_PPG18"),
        ("LCAT_E_POS_0159", 16, "[M+NH4]+", "Isomer_Trap_C16E16_vs_PPG16"),
        ("LCAT_MC_POS_4024", 11, "[M+NH4]+", "Isomer_Trap_C11E11_vs_PPG11"),
    ]
    for fid, n_ppg, add_str, tag in disproof_specs:
        if fid not in feat_by_id:
            continue
        f = feat_by_id[fid]
        _, cid, pol, fmz, frt, grade, role, conts, ncont, pid, act, ann_lvl, ccls, sname = f
        std_ort, std_drt, std_src, std_pool = lookup_ppg_rt_ms1_or_ms2(n_ppg)
        cmeta = get_chemical_metadata("PPG_diol", n_ppg)
        # Theoretical m/z of PPG(n_ppg) in that adduct
        if add_str == "[M+Na]+":
            tmz = M_H2O + n_ppg * M_PO + NA_ION
        elif add_str == "[M+K]+":
            tmz = M_H2O + n_ppg * M_PO + K_ION
        elif add_str == "[M+2NH4]2+":
            tmz = (M_H2O + n_ppg * M_PO + 2 * NH4_ION) / 2.0
        else:
            tmz = M_H2O + n_ppg * M_PO + NH4_ION
        ppm = abs(fmz - tmz) / tmz * 1e6

        # If std_pool empty (n=6), compare against PPG(12) or PPG(11) MS2 for reference cosine
        cmp_pool = std_pool if std_pool else [x for x in ppg_std_ms2 if x["oligomer_n"] in (11, 12)]
        _, c50, c85, nm50, nm85, best_sid, best_ce, best_fsp = best_ms2_cos_against_pool(fid, fmz, cmp_pool)
        drt = abs(frt - std_drt) if pd.notna(std_drt) else np.nan
        # Note PEG 89.060/133.086 presence
        has_peg = count_diag(fid, [89.0597, 133.0859, 177.1121])
        has_ppg = count_diag(fid, [59.0491, 117.0910, 175.1329])
        if tag == "Paper_P0072_PPG12_Disproof":
            note = (
                f"NEGATIVE LEVEL-1 DISPROOF of Paper P0072 'PPG(12) [M+Na]+': authentic PPG(12) elutes at "
                f"Dionex {std_drt:.2f}m (Agilent {std_ort:.2f}m), {drt:.2f} min EARLIER than P0072 ({frt:.2f}m); "
                f"primary A_High Bruker CID40 MS2 ({best_fsp}) has cos50={round(float(c50),4) if pd.notna(c50) else 'NaN'}, "
                f"cos85={round(float(c85),4) if pd.notna(c85) else 'NaN'} (0 matched PPG ions; loses -C4H8, NOT -58.04 PO)"
            )
        elif tag == "Paper_P0071_PPG6_Flag":
            rt_txt = f"Dionex {std_drt:.2f}m (Agilent {std_ort:.2f}m, |dRT|={drt:.2f}m)" if pd.notna(std_drt) else "<2.6m"
            note = (
                f"NEGATIVE LEVEL-1 FLAG on Paper P0071 'PPG(6) [M+K]+': authentic PPG(6) elutes at {rt_txt} vs P0071 at {frt:.2f}m; "
                f"QE HF MS2 shows PEG 89.060/133.086 (cos50={round(float(c50),4) if pd.notna(c50) else 'NaN'}, 0 matched PPG ions); "
                f"C6H14O(C2H4O)6 (hexyl ethoxylate) is a 0.0000 Da exact-mass isomer (C18H38O7) — downgrade/audit in v0.3.0"
            )
        elif tag == "Isomer_Trap_C16E16_vs_PPG16":
            note = (
                f"NEGATIVE LINEAR-PPG(16) DISPROOF + CONFLICT AUDIT ({tag}): v0.2.0 Grade C feature elutes {drt:.2f}m LATER "
                f"({frt:.2f}m vs authentic linear PPG(16) diol {std_drt:.2f}m); Agilent MS2 shows PEG 89/133 while QE HF ({best_fsp}) "
                f"shows PPG-like isomer ladder (cos85={round(float(c85),4) if pd.notna(c85) else 'NaN'} — branched/alkyl-capped PPG isomer, NOT linear PPG(16) diol)"
            )
        else:
            note = (
                f"0.0000 Da EXACT-MASS ISOMER TRAP ({tag}): C{n_ppg}H{2*n_ppg+2}O(C2H4O){n_ppg} ethoxylate == PPG({n_ppg}) ({cmeta['formula']}); "
                f"v0.2.0 elutes {drt:.2f}m LATER ({frt:.2f}m vs authentic PPG({n_ppg}) {std_drt:.2f}m) and fragments to PEG 89/133/177 ({has_peg} PEG ions; cos50={round(float(c50),4) if pd.notna(c50) else 'NaN'}, cos85={round(float(c85),4) if pd.notna(c85) else 'NaN'} vs PPG std)"
            )

        matches.append({
            "match_category": "Negative_Disproof",
            "schymanski_level": "Disproved_Level1_Negative",
            "feature_id": fid,
            "compound_id": cid,
            "polarity": pol,
            "v020_mz": round(fmz, 5),
            "v020_rt_dionex_min": round(frt, 3),
            "v020_grade": grade,
            "v020_role": role,
            "v020_containers": conts,
            "v020_n_containers": ncont,
            "v020_paper_id": clean_str(pid),
            "v020_existing_name": clean_str(sname),
            "std_match_source": best_sid or std_src,
            "std_ce": best_ce or "MS1_Only",
            "std_chemical_name": f"NOT {cmeta['chemical_name']} ({tag})",
            "std_chemical_class": "disproved_isomer_or_paper_error",
            "std_formula": cmeta["formula"],
            "std_smiles": "",
            "std_inchikey": "",
            "std_adduct": add_str,
            "std_isotope_tag": "M0",
            "std_theo_mz": round(tmz, 5),
            "ppm_err": round(ppm, 2),
            "std_obs_rt_min": round(float(std_ort), 3) if pd.notna(std_ort) else np.nan,
            "std_dionex_rt_min": round(float(std_drt), 3) if pd.notna(std_drt) else np.nan,
            "abs_drt_min": round(float(drt), 3) if pd.notna(drt) else np.nan,
            "v020_best_spec_id": best_fsp,
            "ms2_cos50": round(float(c50), 4) if pd.notna(c50) else np.nan,
            "ms2_cos85": round(float(c85), 4) if pd.notna(c85) else np.nan,
            "ms2_n_matched": int(max(nm50, nm85)),
            "n_diag_ions": int(has_ppg),
            "evidence_note": note,
        })

    # Confirm Paper S12 G0018 (LCAT_MC_POS_0010) putative Triton(1) rejection using authentic Triton X-100 standards
    if "LCAT_MC_POS_0010" in feat_by_id:
        f = feat_by_id["LCAT_MC_POS_0010"]
        _, cid, pol, fmz, frt, grade, role, conts, ncont, pid, act, ann_lvl, ccls, sname = f
        tr1_na = M_OCTPH + 1 * M_EO + NA_ION  # 273.18250
        ppm_tr1 = abs(fmz - tr1_na) / tr1_na * 1e6
        tri_pool = [x for x in std_ms2_list if x["series_id"] == "STD_TRITON_X100"]
        _, c50, c85, nm50, nm85, best_sid, best_ce, best_fsp = best_ms2_cos_against_pool("LCAT_MC_POS_0010", fmz, tri_pool)
        matches.append({
            "match_category": "Negative_Disproof",
            "schymanski_level": "Disproved_Level1_Negative",
            "feature_id": "LCAT_MC_POS_0010",
            "compound_id": cid,
            "polarity": pol,
            "v020_mz": round(fmz, 5),
            "v020_rt_dionex_min": round(frt, 3),
            "v020_grade": grade,
            "v020_role": role,
            "v020_containers": conts,
            "v020_n_containers": ncont,
            "v020_paper_id": clean_str(pid),
            "v020_existing_name": clean_str(sname),
            "std_match_source": best_sid or "Pos_Triton-216Kdil_MS1",
            "std_ce": best_ce or "CID40",
            "std_chemical_name": "NOT Triton X-100 EO(1) [M+Na]+ (Paper_S12_G0018_Triton1_Disproof)",
            "std_chemical_class": "disproved_isomer_or_paper_error",
            "std_formula": "C16H26O2",
            "std_smiles": "",
            "std_inchikey": "",
            "std_adduct": "[M+Na]+",
            "std_isotope_tag": "M0",
            "std_theo_mz": round(tr1_na, 5),
            "ppm_err": round(ppm_tr1, 2),
            "std_obs_rt_min": 3.70,
            "std_dionex_rt_min": 3.37,
            "abs_drt_min": round(abs(frt - 3.37), 3),
            "v020_best_spec_id": best_fsp,
            "ms2_cos50": round(float(c50), 4) if pd.notna(c50) else np.nan,
            "ms2_cos85": round(float(c85), 4) if pd.notna(c85) else np.nan,
            "ms2_n_matched": int(max(nm50, nm85)),
            "n_diag_ions": 0,
            "evidence_note": f"NEGATIVE LEVEL-1 CONFIRMATION of Paper S12 G0018 rejection: theoretical Triton X-100 EO(1) [M+Na]+ is 273.1825 (+{ppm_tr1:.2f} ppm off from 273.1860), Triton X-100 MS1 standards lack EO(1) at 273.186, and MS2 fails Triton match (cos50={round(float(c50),4) if pd.notna(c50) else 'NaN'})",
        })

    return pd.DataFrame(matches)


# ==============================================================================
# STAGE 5: AUTOMATED ZERO-DEFECT SELF-AUDIT
# ==============================================================================
def run_self_audit(spec_df, msp_path, ms1_df, match_df, qc_df):
    issues = []
    # 1. All 89 .d folders accounted for
    if len(qc_df) != 89:
        issues.append(f"Expected 89 .d folders in QC table, got {len(qc_df)}")
    if (qc_df["status"] != "OK").any():
        issues.append(f"Non-OK files in QC table: {qc_df[qc_df['status']!='OK']['folder'].tolist()}")

    # 2. Spectrum integrity: 0 empty, 0 <20 mDa splits, 0 >prec+2.0 Da, 0 rel <0.5%
    n_empty, n_splits, n_over_prec, n_low_rel, n_bad_rdkit = 0, 0, 0, 0, 0
    for _, s in spec_df.iterrows():
        pmz = float(s["obs_prec_mz"])
        pks = json.loads(s["peaks_json"])
        if len(pks) == 0:
            n_empty += 1
            continue
        mzs = [p[0] for p in pks]
        ints = [p[1] for p in pks]
        if any(m > pmz + 2.0001 for m in mzs):
            n_over_prec += 1
        if any(iv < 0.499 for iv in ints):
            n_low_rel += 1
        for a, b in zip(mzs, mzs[1:]):
            if (b - a) < 0.020:
                n_splits += 1
                break
        if bool(s["rdkit_validated"]) and pd.notna(s["rdkit_mass_err_mda"]) and float(s["rdkit_mass_err_mda"]) >= 2.0:
            n_bad_rdkit += 1

    # 3. MSP zero-NaN header & entry count check + matchms / pyteomics parse check
    msp_txt = Path(msp_path).read_text(encoding="utf-8")
    n_msp_entries = sum(1 for ln in msp_txt.splitlines() if ln.startswith("NAME:"))
    nan_header_lines = [
        ln for ln in msp_txt.splitlines()
        if (":" in ln and not ln[0].isdigit())
        and re.search(r"(?i)(?:\bNaN\b|=\s*nan\b|:\s*nan\b|:\s*None\b|=\s*None\b)", ln)
    ]

    matchms_ok, matchms_count = False, 0
    try:
        from matchms.importing import load_from_msp
        loaded = list(load_from_msp(str(msp_path)))
        matchms_count = sum(1 for sp in loaded if len(sp.peaks.mz) > 0)
        matchms_ok = (matchms_count == len(spec_df))
    except Exception as ex:
        issues.append(f"matchms MSP parse failed: {ex}")

    if n_empty > 0: issues.append(f"n_empty={n_empty}")
    if n_splits > 0: issues.append(f"n_splits_lt20mDa={n_splits}")
    if n_over_prec > 0: issues.append(f"n_over_prec_plus2Da={n_over_prec}")
    if n_low_rel > 0: issues.append(f"n_low_rel_lt0p5pct={n_low_rel}")
    if n_bad_rdkit > 0: issues.append(f"n_bad_rdkit_ge2mDa={n_bad_rdkit}")
    if n_msp_entries != len(spec_df): issues.append(f"MSP count {n_msp_entries} != table {len(spec_df)}")
    if nan_header_lines: issues.append(f"NaN MSP headers: {nan_header_lines[:3]}")
    if not matchms_ok: issues.append(f"matchms parsed {matchms_count} != {len(spec_df)}")

    return {
        "status": "PASS" if not issues else "FAIL",
        "issues": issues,
        "n_folders_processed": int(len(qc_df)),
        "n_spectra_exported": int(len(spec_df)),
        "n_msp_entries": int(n_msp_entries),
        "matchms_roundtrip_count": int(matchms_count),
        "n_empty_spectra": int(n_empty),
        "n_lt20mDa_splits": int(n_splits),
        "n_gt_prec_plus2Da": int(n_over_prec),
        "n_lt0p5pct_peaks": int(n_low_rel),
        "n_rdkit_err_ge2mDa": int(n_bad_rdkit),
        "n_nan_msp_headers": int(len(nan_header_lines)),
    }


# ==============================================================================
# MAIN PIPELINE
# ==============================================================================
def main():
    t_start = time.perf_counter()
    print("=== Lipid CAT v0.3.0 Step 3B-1: Extracting ALL 89 Contaminant Standards ===", flush=True)
    rt_mapper = AgilentRtMapper(AGILENT_RT_MAP_JSON)

    ag_folders = sorted(p for p in AGILENT_DIR.iterdir() if p.is_dir() and p.name.endswith(".d"))
    br_folders = sorted(p for p in BRUKER_DIR.iterdir() if p.is_dir() and p.name.endswith(".d"))
    print(f"Discovered {len(ag_folders)} Agilent + {len(br_folders)} Bruker = {len(ag_folders)+len(br_folders)} .d folders.", flush=True)
    assert len(ag_folders) + len(br_folders) == 89, f"Expected 89 .d folders, found {len(ag_folders)+len(br_folders)}"

    qc_rows = []
    ms1_rows = []
    ms2_raw_recs = []
    skipped_typos = []

    # 1) Process ALL MS1 folders first (9 Agilent + 1 Bruker) to build the ContStd-421 <-> Bruker PDMS RT bridge!
    print("\n--- Stage 1: Extracting 10 MS1 Standard Files & Building Bruker Oct-2025 PDMS RT Bridge ---", flush=True)
    for dp in ag_folders:
        toks = dp.name[:-2].split("_")
        pol, std_tok, ms_type, ce_tok, _, rep_tok = toks[0], toks[1], toks[2], toks[3], toks[4], toks[5]
        if ms_type == "MS1":
            rows, qc = extract_agilent_ms1_file(dp, std_tok, pol, rep_tok, rt_mapper)
            ms1_rows.extend(rows)
            qc_rows.append(qc)
            print(f"  [MS1] {dp.name}: {qc['n_ms1_scans']} scans, {qc['n_extracted']} apexes ({qc['elapsed_sec']:.2f}s)", flush=True)

    for dp in br_folders:
        toks = dp.name[:-2].split("_")
        ms_type = toks[2]
        if ms_type == "MS1":
            rows, qc = extract_bruker_ms1_file(dp)
            ms1_rows.extend(rows)
            qc_rows.append(qc)
            print(f"  [MS1] {dp.name}: {qc['n_ms1_scans']} scans, {qc['n_extracted']} apexes ({qc['elapsed_sec']:.2f}s)", flush=True)

    ms1_df = pd.DataFrame(ms1_rows)
    bruker_rt_bridge_fn, bridge_info = build_bruker_pdms_rt_bridge(ms1_df)
    print(
        f"  Bruker Oct-2025 PDMS RT Bridge built: {bridge_info['n_anchors']} anchors "
        f"({bridge_info['n_knots']} knots, shift {bridge_info['shift_min_range']}m, "
        f"LOO med resid={bridge_info['loo_med_abs_resid_min']}m)",
        flush=True,
    )

    # Apply bridge to Bruker MS1 rows
    br_mask = ms1_df["platform"] == "Bruker_maXisII"
    ms1_df.loc[br_mask, "dionex_rt_min"] = ms1_df.loc[br_mask, "obs_rt_min"].apply(lambda x: round(bruker_rt_bridge_fn(x), 3))

    # 2) Process ALL 73 Agilent MS2 folders
    print("\n--- Stage 2A: Extracting 73 Agilent Targeted MS2 Standard Files ---", flush=True)
    for dp in ag_folders:
        toks = dp.name[:-2].split("_")
        pol, std_tok, ms_type, ce_tok, _, rep_tok = toks[0], toks[1], toks[2], toks[3], toks[4], toks[5]
        if ms_type == "MS2":
            recs, typos, qc = extract_agilent_ms2_file(dp, std_tok, ce_tok, rep_tok, rt_mapper)
            ms2_raw_recs.extend(recs)
            skipped_typos.extend(typos)
            qc_rows.append(qc)
    print(
        f"  Agilent MS2 complete: {sum(1 for q in qc_rows if q['platform']=='Agilent_6546_QTOF' and q['ms_type']=='MS2')} files, "
        f"{len(ms2_raw_recs)} raw target spectra ({sum(q['elapsed_sec'] for q in qc_rows if q['platform']=='Agilent_6546_QTOF' and q['ms_type']=='MS2'):.1f}s)",
        flush=True,
    )

    # 3) Process ALL 6 Bruker MS2 folders
    print("\n--- Stage 2B: Extracting 6 Bruker Siloxane-PDMS Targeted MS2 Files ---", flush=True)
    br_ms2_start = len(ms2_raw_recs)
    for dp in br_folders:
        toks = dp.name[:-2].split("_")
        ms_type, ce_tok, rep_tok = toks[2], toks[3], toks[5]
        if ms_type == "MS2":
            recs, typos, qc = extract_bruker_ms2_file(dp, ce_tok, rep_tok, bruker_rt_bridge_fn)
            ms2_raw_recs.extend(recs)
            skipped_typos.extend(typos)
            qc_rows.append(qc)
            print(f"  [MS2] {dp.name}: {qc['n_ms2_scans']} MS2 scans, {qc['n_extracted']}/{qc['n_targets']} targets ({qc['elapsed_sec']:.2f}s)", flush=True)
    print(f"  Bruker MS2 complete: {len(ms2_raw_recs) - br_ms2_start} target spectra", flush=True)

    # 4) Deduplicate -Redo bins, CID60 B05==B06, and overlapping bin targets
    deduped_recs, dedup_log = deduplicate_standard_spectra(ms2_raw_recs)
    spec_cols = [
        "std_spectrum_id", "platform", "analyzer_type", "acq_mode", "source_file",
        "std_token", "polarity", "collision_energy", "rep_token", "is_redo",
        "series_id", "oligomer_n", "chemical_name", "chemical_class",
        "formula", "exact_neutral_mass", "smiles", "inchikey",
        "rdkit_validated", "rdkit_mass_err_mda", "structure_ambiguity_note",
        "adduct", "charge", "isotope_tag",
        "theo_m0_mz", "theo_prec_mz", "obs_prec_mz", "prec_offset_ppm",
        "sched_rt_min", "obs_rt_min", "dionex_rt_min", "rt_cal_source",
        "n_raw_scans", "n_nonempty_scans", "n_sel_scans",
        "max_ms1_int", "max_ms2_bp", "precursor_purity", "ms2_snr",
        "n_peaks", "n_non_prec_gt5pct", "precursor_iso_frac", "quality_tier",
        "peaks_json",
    ]
    spec_df = pd.DataFrame(deduped_recs)[spec_cols].reset_index(drop=True)
    qc_df = pd.DataFrame(qc_rows).sort_values(["platform", "folder"]).reset_index(drop=True)

    print(
        f"\n--- Stage 3: Writing Clean Reference Panel ({len(spec_df)} deduplicated spectra; {len(dedup_log)} deduped; {len(skipped_typos)} typos skipped) ---",
        flush=True,
    )
    spec_pq = OUT_DIR / "level1_authentic_standards_spectra.parquet"
    spec_csv = OUT_DIR / "level1_authentic_standards_spectra.csv"
    spec_msp = OUT_DIR / "level1_authentic_standards_spectra.msp"
    spec_df.to_parquet(spec_pq, index=False)
    spec_df.to_csv(spec_csv, index=False)
    n_msp = write_level1_standards_msp(spec_df, spec_msp)

    ms1_df.to_parquet(OUT_DIR / "level1_standards_ms1_apexes.parquet", index=False)
    ms1_df.to_csv(OUT_DIR / "level1_standards_ms1_apexes.csv", index=False)
    qc_df.to_csv(OUT_DIR / "per_file_qc.csv", index=False)
    (OUT_DIR / "bruker_pdms_rt_bridge.json").write_text(json.dumps(bridge_info, indent=2), encoding="utf-8")

    # 5) Strict v0.2.0 Level 1 Matching & Negative Disproof Audit
    print("\n--- Stage 4: Running Strict v0.2.0 Level 1 Matching & Negative Disproof Audit ---", flush=True)
    match_df = run_v020_level1_matching(spec_df, ms1_df, bruker_rt_bridge_fn)
    match_csv = OUT_DIR / "level1_v020_matches.csv"
    match_df.to_csv(match_csv, index=False)

    # 6) Automated Self-Audit
    print("\n--- Stage 5: Running Automated Zero-Defect Self-Audit ---", flush=True)
    audit = run_self_audit(spec_df, spec_msp, ms1_df, match_df, qc_df)
    total_elapsed = time.perf_counter() - t_start

    summary = {
        "version": "v0.3.0-step3b1-level1",
        "elapsed_sec": round(total_elapsed, 2),
        "n_folders_total": int(len(qc_df)),
        "n_folders_agilent": int((qc_df["platform"] == "Agilent_6546_QTOF").sum()),
        "n_folders_bruker": int((qc_df["platform"] == "Bruker_maXisII").sum()),
        "ms1_apexes_total": int(len(ms1_df)),
        "ms1_apexes_by_std": ms1_df.groupby(["platform", "std_token", "polarity"]).size().reset_index(name="n").to_dict(orient="records"),
        "ms2_raw_extracted": int(len(ms2_raw_recs)),
        "ms2_deduped_removed": int(len(dedup_log)),
        "ms2_final_spectra": int(len(spec_df)),
        "ms2_msp_written": int(n_msp),
        "ms2_by_series_and_ce": spec_df.groupby(["platform", "series_id", "collision_energy"]).size().reset_index(name="n").to_dict(orient="records"),
        "ms2_by_quality_tier": spec_df["quality_tier"].value_counts().to_dict(),
        "ms2_rdkit_validated_count": int(spec_df["rdkit_validated"].sum()),
        "ms2_unambiguous_smiles_count": int((spec_df["smiles"].astype(str) != "").sum()),
        "ms2_max_rdkit_mass_err_mda": round(float(spec_df["rdkit_mass_err_mda"].dropna().max()), 6) if spec_df["rdkit_mass_err_mda"].notna().any() else None,
        "skipped_method_typo_targets": skipped_typos,
        "dedup_summary": {
            "n_deduped": int(len(dedup_log)),
            "sample": dedup_log[:12],
        },
        "bruker_pdms_rt_bridge": {
            "n_anchors": bridge_info["n_anchors"],
            "n_knots": bridge_info["n_knots"],
            "shift_min_range": bridge_info["shift_min_range"],
            "loo_med_abs_resid_min": bridge_info["loo_med_abs_resid_min"],
            "loo_max_abs_resid_min": bridge_info["loo_max_abs_resid_min"],
        },
        "v020_matches_summary": {
            "total_rows": int(len(match_df)),
            "by_category": match_df["match_category"].value_counts().to_dict() if len(match_df) else {},
            "by_schymanski_level": match_df["schymanski_level"].value_counts().to_dict() if len(match_df) else {},
            "by_chemical_class_and_category": (
                match_df.groupby(["match_category", "std_chemical_class"]).size().reset_index(name="n").to_dict(orient="records")
                if len(match_df) else []
            ),
            "strict_level1_ms2_features": int(
                match_df[match_df["match_category"].str.startswith("Strict_Level1")]["feature_id"].nunique()
            ) if len(match_df) else 0,
            "std_ms1rt_diagms2_features": int(
                match_df[match_df["match_category"] == "Std_MS1RT_DiagMS2"]["feature_id"].nunique()
            ) if len(match_df) else 0,
            "grade_d_ms1_features": int(
                match_df[match_df["match_category"] == "Std_MS1RT_GradeD"]["feature_id"].nunique()
            ) if len(match_df) else 0,
            "negative_disproof_features": int(
                match_df[match_df["match_category"] == "Negative_Disproof"]["feature_id"].nunique()
            ) if len(match_df) else 0,
        },
        "self_audit": audit,
    }
    (OUT_DIR / "level1_extraction_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"\n=== DONE in {total_elapsed:.2f}s | Self-Audit: {audit['status']} ===", flush=True)
    print(f"  Spectra exported: {len(spec_df)} (tiers={summary['ms2_by_quality_tier']})", flush=True)
    print(f"  v0.2.0 matches:   {summary['v020_matches_summary']['by_category']}", flush=True)
    if audit["issues"]:
        print("  AUDIT ISSUES:", audit["issues"], flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
