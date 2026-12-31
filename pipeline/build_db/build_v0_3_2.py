#!/usr/bin/env python3
"""
Build Lipid CAT Multi-Container Reference Database v0.3.2
(Chromatographic Tail Consolidation, High-Cosine In-DB Annotation Propagation,
 and False Low-CE vs High-CE MS2 Conflict Cleanup).

Deterministically builds v0.3.2 atop the frozen, already-sanitized v0.3.1 SQLite
snapshot (`processed_data/exploration/05_v030_annotation/v031_frozen_snapshot/`),
applying three verified curation operations:

  1. Retire 23 verified monotonic post-peak chromatographic tail features
     (dual-evidence gate: same-container/instrument MS2 BP ratio <= 0.35,
      upstream aligned MS1 height ratio <= 0.35, 0.30 < dRT <= 3.50 min,
      cos_noprec >= 0.90, both chromatographic_peak):
       - Removes 23 singleton compounds, 23 features (all LCAT_MC_*, 0 paper,
         0 Corning, 0 WARN_QUANT_INTERFERENCE), 33 spectra, 23 evidence rows.
       - Includes Irgafos 168 tails LCAT_MC_POS_0956 & LCAT_MC_POS_2828 -> LCAT_E_POS_0001,
         Ox-Irgafos 168 [2M+H]+ tails 5505/5506/5507 -> LCAT_E_POS_0284,
         Erucyl erucamide 2810/2813 -> 0954, Des-pivaloyl Irgaclear XT 0236 -> 0235,
         plus 15 verified Fisher/Axygen overloaded tails.
       - Keeps LCAT_MC_POS_0099 (Butylparaben isomer) protected.
       - Exports transparent audit manifest `ref_db/audit/v0_3_2_tail_consolidation.csv`.

  2. In-DB high-cosine MS/MS annotation propagation (23 surviving Level_5 targets:
     15 Tier 1 from Level_1/2a + 8 Tier 2 from Level_2b; |dppm| <= 3.0 ppm,
     cos >= 0.90, >= 1 high-CE spectrum) -> Level_2b (`InternalMS2Propagation`):
       - All 23 compounds promoted to Level_2b with empty SMILES/InChIKey (strict Policy A2).
       - 13 endogenous lipid / fatty-amide mimic compounds (14 features including
         co-eluting C22H43NO [M-H2O+H]+ sibling LCAT_MC_POS_1512 in LCAT_MC_CMP_1439)
         protected as WARN_QUANT_INTERFERENCE (`is_endogenous_lipid_mimic=1`,
         `CONFIRMED_ENDOGENOUS_MIMIC`).
       - 10 exogenous Level_2b compounds kept `EXCLUDE_UNANNOTATED_LEACHABLE`
         (NEVER promoted to `EXCLUDE_CONFIRMED_EXOGENOUS` per strict Policy A2).

  3. Clear Tier A (71 Grade A features, 77 low-CE minority spectra) + Tier B
     (2 B4_OffRT-confirmed features LCAT_MC_POS_0180 & LCAT_MC_POS_0122, 3 spectra)
     false low-CE vs high-CE `ms2_conflict_flag=1` flags (73 features, 80 spectra total):
       - Recomputes feature/compound `ms2_conflict_flag`, `quality_grade`, `library_role`,
         `is_primary_representative`, `n_spectra_core_AHigh`, `candidate_substatus`, and
         `feature_container_evidence` (`has_ms2`, `best_ms2_grade_in_container`).
       - Upgrades LCAT_MC_POS_0180 (C -> A, Core) and LCAT_MC_POS_0122 (B -> A, Core).
       - Leaves Tier C (147) and true conflicts (84) untouched (231 conflicted features remain).

Protected directories (NEVER modified):
  raw_data/, literature/, target_lists/, processed_data/others/, admin/
"""

import argparse
import json
import math
import re
import shutil
import sqlite3
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi

RDLogger.DisableLog("rdApp.*")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_public_files import INTERNAL  # noqa: E402
from web_labels import category_of, short_name  # noqa: E402

# ==============================================================================
# PATHS & CONSTANTS
# ==============================================================================
REPO_ROOT = Path(__file__).resolve().parents[2]
REF_DB_ROOT = REPO_ROOT / "ref_db"
TABLES_DIR = REF_DB_ROOT / "tables"
LIBS_DIR = REF_DB_ROOT / "libraries"
AUDIT_DIR = REF_DB_ROOT / "audit"

VERSION = "v0.3.2"
BASELINE_VERSION = "v0.3.1"
SQLITE_PATH = REF_DB_ROOT / f"lipid_cat_{VERSION}.sqlite"
TAIL_MANIFEST_CSV = AUDIT_DIR / "v0_3_2_tail_consolidation.csv"
ION_MERGE_MANIFEST_CSV = AUDIT_DIR / "v0_3_2_rt_free_ion_merge_manifest.csv"
DUAL_POL_MERGE_MANIFEST_CSV = AUDIT_DIR / "v0_3_2_dual_polarity_merge_manifest.csv"

ANNO_DIR = REPO_ROOT / "processed_data" / "exploration" / "05_v030_annotation"
V031_CACHE_DIR = ANNO_DIR / "v031_frozen_snapshot"

CONTAINER_ORDER = ["Eppendorf", "Fisher", "Axygen", "Corning"]
PLATFORM_ORDER = ["Bruker_maXisII", "Thermo_QExactive_HF", "Agilent_6546_QTOF", "Thermo_Exploris240"]
GRADE_RANK = {"A": 4, "B": 3, "C": 2, "D": 1}
ROLE_RANK = {"PRIMARY_MS2_CORE": 3, "PRIMARY_MS2_EXTENDED": 2, "CANDIDATE_MS1_POOL": 1}
SCHYMANSKI_RANK = {
    "Level_1": 7,
    "Level_2a": 6,
    "Level_2b": 5,
    "Level_3": 4,
    "Level_4": 3,
    "Level_5": 2,
    "Unannotated_Paper_Discrepancy": 1,
}
BLANK_COVERAGE_PRECEDENCE = {
    "Strong_MultiPlat_SameDayBlk": 10,
    "SinglePlat_SameDayBlk": 9,
    "in_blank_range_250_1000": 8,
    "out_of_blank_range_lt250": 7,
    "out_of_blank_range_gt1000": 6,
    "exploris_gt1000_singleplat_rescue": 5,
    "Paper_UBQ_Curated": 4,
    "Corning_2023_UBQ_3of3_paper": 3,
    "Corning_2023_Raw_Rescued": 2,
    "unlinked_ms1": 1,
}
BLANK_TIER_PRECEDENCE = {
    "Strong_MultiPlat_SameDayBlk": 12,
    "SinglePlat_SameDayBlk": 11,
    "2026_BlankEnriched_in_blank_range_250_1000": 10,
    "2026_BlankEnriched_out_of_blank_range_lt250": 9,
    "2026_BlankEnriched_exploris_gt1000_singleplat_rescue": 8,
    "2026_BlankEnriched_unlinked_ms1": 7,
    "2026_MS1_2Plat_in_blank_range_250_1000": 6,
    "2026_MS1_2Plat_out_of_blank_range_lt250": 5,
    "2026_MS1_2Plat_out_of_blank_range_gt1000": 4,
    "Paper_UBQ_Curated": 3,
    "Corning_2023_UBQ_3of3_paper": 2,
    "Corning_2023_Raw_Rescued": 1,
}
CONFIDENCE_TIER_PRECEDENCE = {
    "T1_Gold_MultiPlat": 3,
    "T2_Verified_UBQ_or_MultiPlat": 2,
    "T3_SinglePlat_HighQual": 1,
}
ACTION_PRECEDENCE = {
    "WARN_QUANT_INTERFERENCE": 4,
    "EXCLUDE_CONFIRMED_EXOGENOUS": 3,
    "EXCLUDE_SOLVENT_BACKGROUND": 2,
    "EXCLUDE_UNANNOTATED_LEACHABLE": 1,
}
ACTION_TO_ENDO_STATUS = {
    "WARN_QUANT_INTERFERENCE": "CONFIRMED_ENDOGENOUS_MIMIC",
    "EXCLUDE_CONFIRMED_EXOGENOUS": "CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND": "SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE": "UNANNOTATED_LEACHABLE",
}
TIER_RANK = {
    "A_High": 6,
    "B5_SinglePlat_Gt1000Da": 5,
    "B4_OffRT": 4,
    "B1_Chimeric": 3,
    "B2_LowFrag": 2,
    "B3_UnverifiedPurity_2023CSV": 1,
    "C_LowSignal": 0,
}
EXTENDED_TIERS = {
    "A_High",
    "B1_Chimeric",
    "B2_LowFrag",
    "B3_UnverifiedPurity_2023CSV",
    "B4_OffRT",
    "B5_SinglePlat_Gt1000Da",
}
HIGH_CE_SUBSTRINGS = ("30", "35", "40", "45", "50", "60")
BAD_STRS = {"", "nan", "none", "null", "na", "n/a"}

ATOM_MASS = {
    "H": 1.00782503223, "B": 11.00930536, "C": 12.0, "N": 14.00307400443, "O": 15.99491461957,
    "F": 18.99840316273, "Na": 22.9897692820, "Mg": 23.9850417, "Si": 27.97692653465,
    "P": 30.97376199842, "S": 31.9720711744, "Cl": 34.968852682,
    "K": 38.9637064864, "Ca": 39.96259086, "Br": 78.9183376, "I": 126.9044719, "D": 2.01410177812,
    "e": 0.000548579909,
}

ADDUCT_SPEC_MAP = {
    "[M+H]+": (1, ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    "[M+NH4]+": (1, ATOM_MASS["N"] + 4 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    "[M+Na]+": (1, ATOM_MASS["Na"] - ATOM_MASS["e"], 1),
    "[M+K]+": (1, ATOM_MASS["K"] - ATOM_MASS["e"], 1),
    "[M+ACN+NH4]+": (1, 2 * ATOM_MASS["C"] + 7 * ATOM_MASS["H"] + 2 * ATOM_MASS["N"] - ATOM_MASS["e"], 1),
    "[M-H2O+H]+": (1, -ATOM_MASS["O"] - ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    "[M-NH3+H]+": (1, -ATOM_MASS["N"] - 2 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    "[M-NH3-H2O+H]+": (1, -ATOM_MASS["N"] - ATOM_MASS["O"] - 4 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    "[M-C4H8+H]+": (1, -4 * ATOM_MASS["C"] - 7 * ATOM_MASS["H"] - ATOM_MASS["e"], 1),
    "[M]+": (1, -ATOM_MASS["e"], 1),
}

# ==============================================================================
# DETERMINISTIC EMBEDDED v0.3.2 CURATION TABLES (100% SELF-CONTAINED)
# ==============================================================================

# 1. Exact 23 verified monotonic post-peak chromatographic tail retirements
#    (bp_ratio <= 0.35, ms1_height_ratio <= 0.35, 0.30 < dRT <= 3.50 min, cos >= 0.90)
RETIRED_TAIL_SPECS = [
    {
        "retired_feature_id": "LCAT_MC_POS_1010", "retired_compound_id": "LCAT_MC_CMP_1007",
        "parent_feature_id": "LCAT_MC_POS_1009", "parent_compound_id": "LCAT_MC_CMP_1006",
        "parent_name": "Hydroxyalkyl phosphite/phosphate hydrolyzate (C5H11O5P)",
        "polarity": "Pos", "canonical_mz": 183.04194, "delta_ppm": 0.382,
        "tail_rt_min": 1.625, "parent_rt_min": 1.136, "delta_rt_min": 0.489,
        "max_cos50": 0.99993, "bp_ratio": 0.31422, "ms1_height_ratio": 0.10219,
        "containers": "Axygen", "n_retired_spectra": 2,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_0236", "retired_compound_id": "LCAT_MC_CMP_0233",
        "parent_feature_id": "LCAT_MC_POS_0235", "parent_compound_id": "LCAT_MC_CMP_0232",
        "parent_name": "Des-pivaloyl Irgaclear XT 386 [N,N'-(5-amino-1,3-phenylene)bis(2,2-dimethylpropanamide)]",
        "polarity": "Pos", "canonical_mz": 292.20242, "delta_ppm": 0.137,
        "tail_rt_min": 2.756, "parent_rt_min": 1.730, "delta_rt_min": 1.026,
        "max_cos50": 0.99890, "bp_ratio": 0.05068, "ms1_height_ratio": 0.12208,
        "containers": "Fisher", "n_retired_spectra": 3,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_1528", "retired_compound_id": "LCAT_MC_CMP_1525",
        "parent_feature_id": "LCAT_MC_POS_1529", "parent_compound_id": "LCAT_MC_CMP_1526",
        "parent_name": "",
        "polarity": "Pos", "canonical_mz": 325.31045, "delta_ppm": 2.951,
        "tail_rt_min": 10.180, "parent_rt_min": 6.705, "delta_rt_min": 3.475,
        "max_cos50": 0.94860, "bp_ratio": 0.19325, "ms1_height_ratio": 0.13899,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_1064", "retired_compound_id": "LCAT_MC_CMP_1061",
        "parent_feature_id": "LCAT_MC_POS_1062", "parent_compound_id": "LCAT_MC_CMP_1059",
        "parent_name": "Alkylaryl methylphosphonate ester (C15H23O6P)",
        "polarity": "Pos", "canonical_mz": 331.13121, "delta_ppm": 2.688,
        "tail_rt_min": 3.700, "parent_rt_min": 1.420, "delta_rt_min": 2.280,
        "max_cos50": 0.96882, "bp_ratio": 0.00600, "ms1_height_ratio": 0.00188,
        "containers": "Axygen", "n_retired_spectra": 2,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_3721", "retired_compound_id": "LCAT_MC_CMP_3718",
        "parent_feature_id": "LCAT_MC_POS_1120", "parent_compound_id": "LCAT_MC_CMP_1117",
        "parent_name": "Oxygenated Fatty Esters (Epoxystearates / Wax Esters), Alkanolamine Esters & Late-RT MG Mass-Mimics",
        "polarity": "Pos", "canonical_mz": 411.38291, "delta_ppm": 2.868,
        "tail_rt_min": 8.580, "parent_rt_min": 8.072, "delta_rt_min": 0.508,
        "max_cos50": 0.91450, "bp_ratio": 0.13833, "ms1_height_ratio": 0.04968,
        "containers": "Axygen", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_1974", "retired_compound_id": "LCAT_MC_CMP_1971",
        "parent_feature_id": "LCAT_MC_POS_0607", "parent_compound_id": "LCAT_MC_CMP_0604",
        "parent_name": "High-MW C_nH_{2n+3}NO Alkylamine Oxides & Ethoxylated Alkylamine Antistatic Waxes",
        "polarity": "Pos", "canonical_mz": 426.46679, "delta_ppm": 1.548,
        "tail_rt_min": 20.596, "parent_rt_min": 19.425, "delta_rt_min": 1.171,
        "max_cos50": 0.96681, "bp_ratio": 0.00473, "ms1_height_ratio": 0.00230,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_1975", "retired_compound_id": "LCAT_MC_CMP_1972",
        "parent_feature_id": "LCAT_MC_POS_0607", "parent_compound_id": "LCAT_MC_CMP_0604",
        "parent_name": "High-MW C_nH_{2n+3}NO Alkylamine Oxides & Ethoxylated Alkylamine Antistatic Waxes",
        "polarity": "Pos", "canonical_mz": 426.46680, "delta_ppm": 1.524,
        "tail_rt_min": 21.151, "parent_rt_min": 19.425, "delta_rt_min": 1.726,
        "max_cos50": 0.94457, "bp_ratio": 0.00182, "ms1_height_ratio": 0.00254,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_5728", "retired_compound_id": "LCAT_MC_CMP_5725",
        "parent_feature_id": "LCAT_MC_POS_3799", "parent_compound_id": "LCAT_MC_CMP_3796",
        "parent_name": "",
        "polarity": "Pos", "canonical_mz": 465.18088, "delta_ppm": 0.602,
        "tail_rt_min": 3.294, "parent_rt_min": 2.317, "delta_rt_min": 0.977,
        "max_cos50": 0.99206, "bp_ratio": 0.06642, "ms1_height_ratio": 0.02532,
        "containers": "Axygen", "n_retired_spectra": 2,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_0718", "retired_compound_id": "LCAT_MC_CMP_0715",
        "parent_feature_id": "LCAT_MC_POS_0717", "parent_compound_id": "LCAT_MC_CMP_0714",
        "parent_name": "HALS (2,2,6,6-Tetramethylpiperidine Hindered Amine Light Stabilizers \u2014 Tinuvin/Chimassorb Family)",
        "polarity": "Pos", "canonical_mz": 486.42892, "delta_ppm": 0.884,
        "tail_rt_min": 3.032, "parent_rt_min": 1.452, "delta_rt_min": 1.580,
        "max_cos50": 0.98362, "bp_ratio": 0.11640, "ms1_height_ratio": 0.00024,
        "containers": "Fisher", "n_retired_spectra": 3,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_2315", "retired_compound_id": "LCAT_MC_CMP_2312",
        "parent_feature_id": "LCAT_MC_POS_0763", "parent_compound_id": "LCAT_MC_CMP_0760",
        "parent_name": "High-MW C_nH_{2n+3}NO Alkylamine Oxides & Ethoxylated Alkylamine Antistatic Waxes",
        "polarity": "Pos", "canonical_mz": 510.56066, "delta_ppm": 2.252,
        "tail_rt_min": 24.325, "parent_rt_min": 22.282, "delta_rt_min": 2.043,
        "max_cos50": 0.99164, "bp_ratio": 0.23783, "ms1_height_ratio": 0.00716,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_2408", "retired_compound_id": "LCAT_MC_CMP_2405",
        "parent_feature_id": "LCAT_MC_POS_2409", "parent_compound_id": "LCAT_MC_CMP_2406",
        "parent_name": "",
        "polarity": "Pos", "canonical_mz": 534.59682, "delta_ppm": 1.272,
        "tail_rt_min": 19.733, "parent_rt_min": 18.008, "delta_rt_min": 1.725,
        "max_cos50": 0.97693, "bp_ratio": 0.03315, "ms1_height_ratio": 0.07407,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_2533", "retired_compound_id": "LCAT_MC_CMP_2530",
        "parent_feature_id": "LCAT_MC_POS_2532", "parent_compound_id": "LCAT_MC_CMP_2529",
        "parent_name": "",
        "polarity": "Pos", "canonical_mz": 564.64412, "delta_ppm": 1.133,
        "tail_rt_min": 20.519, "parent_rt_min": 19.353, "delta_rt_min": 1.166,
        "max_cos50": 0.98631, "bp_ratio": 0.00593, "ms1_height_ratio": 0.00541,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_3963", "retired_compound_id": "LCAT_MC_CMP_3960",
        "parent_feature_id": "LCAT_MC_POS_0887", "parent_compound_id": "LCAT_MC_CMP_0884",
        "parent_name": "1,3-Bis[(3,5-ditert-butyl-4-hydroxyphenyl)methyl]-5-methyl-1,3,5-triazinane-2,4,6-trione (SIRIUS6/CSI putative)",
        "polarity": "Pos", "canonical_mz": 597.40371, "delta_ppm": 2.461,
        "tail_rt_min": 7.644, "parent_rt_min": 5.711, "delta_rt_min": 1.933,
        "max_cos50": 0.98233, "bp_ratio": 0.10936, "ms1_height_ratio": 0.00235,
        "containers": "Axygen", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_2810", "retired_compound_id": "LCAT_MC_CMP_2807",
        "parent_feature_id": "LCAT_MC_POS_0954", "parent_compound_id": "LCAT_MC_CMP_0951",
        "parent_name": "Erucyl erucamide (N-(13-docosenyl)-13-docosenamide, C44H85NO)",
        "polarity": "Pos", "canonical_mz": 644.67037, "delta_ppm": 1.381,
        "tail_rt_min": 22.908, "parent_rt_min": 20.603, "delta_rt_min": 2.305,
        "max_cos50": 0.98807, "bp_ratio": 0.20978, "ms1_height_ratio": 0.08704,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_2813", "retired_compound_id": "LCAT_MC_CMP_2810",
        "parent_feature_id": "LCAT_MC_POS_0954", "parent_compound_id": "LCAT_MC_CMP_0951",
        "parent_name": "Erucyl erucamide (N-(13-docosenyl)-13-docosenamide, C44H85NO)",
        "polarity": "Pos", "canonical_mz": 644.67145, "delta_ppm": 0.295,
        "tail_rt_min": 23.768, "parent_rt_min": 20.603, "delta_rt_min": 3.165,
        "max_cos50": 0.98957, "bp_ratio": 0.20542, "ms1_height_ratio": 0.10409,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_3999", "retired_compound_id": "LCAT_MC_CMP_3996",
        "parent_feature_id": "LCAT_MC_POS_2817", "parent_compound_id": "LCAT_MC_CMP_2814",
        "parent_name": "Oxidized polypropylene wax oligomer (C45H88O1, RDB=2)",
        "polarity": "Pos", "canonical_mz": 645.69034, "delta_ppm": 1.874,
        "tail_rt_min": 24.754, "parent_rt_min": 23.421, "delta_rt_min": 1.333,
        "max_cos50": 0.99047, "bp_ratio": 0.19927, "ms1_height_ratio": 0.10437,
        "containers": "Axygen", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_2828", "retired_compound_id": "LCAT_MC_CMP_2825",
        "parent_feature_id": "LCAT_E_POS_0001", "parent_compound_id": "LCAT_E_CMP_0001",
        "parent_name": "Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphite]",
        "polarity": "Pos", "canonical_mz": 647.45817, "delta_ppm": 1.251,
        "tail_rt_min": 20.329, "parent_rt_min": 17.786, "delta_rt_min": 2.543,
        "max_cos50": 0.96573, "bp_ratio": 0.05122, "ms1_height_ratio": 0.00213,
        "containers": "Fisher", "n_retired_spectra": 2,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_0956", "retired_compound_id": "LCAT_MC_CMP_0953",
        "parent_feature_id": "LCAT_E_POS_0001", "parent_compound_id": "LCAT_E_CMP_0001",
        "parent_name": "Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphite]",
        "polarity": "Pos", "canonical_mz": 647.45900, "delta_ppm": 0.031,
        "tail_rt_min": 19.547, "parent_rt_min": 17.786, "delta_rt_min": 1.761,
        "max_cos50": 0.99698, "bp_ratio": 0.07267, "ms1_height_ratio": 0.00235,
        "containers": "Fisher", "n_retired_spectra": 3,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_3036", "retired_compound_id": "LCAT_MC_CMP_3033",
        "parent_feature_id": "LCAT_MC_POS_0999", "parent_compound_id": "LCAT_MC_CMP_0996",
        "parent_name": "High-MW C_nH_{2n+3}NO Alkylamine Oxides & Ethoxylated Alkylamine Antistatic Waxes",
        "polarity": "Pos", "canonical_mz": 720.79592, "delta_ppm": 0.569,
        "tail_rt_min": 24.651, "parent_rt_min": 24.020, "delta_rt_min": 0.631,
        "max_cos50": 0.97083, "bp_ratio": 0.06090, "ms1_height_ratio": 0.09085,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_4992", "retired_compound_id": "LCAT_MC_CMP_4989",
        "parent_feature_id": "LCAT_MC_POS_4987", "parent_compound_id": "LCAT_MC_CMP_4984",
        "parent_name": "",
        "polarity": "Pos", "canonical_mz": 1170.29955, "delta_ppm": 1.436,
        "tail_rt_min": 22.689, "parent_rt_min": 22.226, "delta_rt_min": 0.463,
        "max_cos50": 0.98465, "bp_ratio": 0.34777, "ms1_height_ratio": 0.23140,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_5505", "retired_compound_id": "LCAT_MC_CMP_5502",
        "parent_feature_id": "LCAT_E_POS_0284", "parent_compound_id": "LCAT_E_CMP_0002",
        "parent_name": "Alcanox 240 / Oxidized Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphate]",
        "polarity": "Pos", "canonical_mz": 1325.90204, "delta_ppm": 1.523,
        "tail_rt_min": 15.674, "parent_rt_min": 13.854, "delta_rt_min": 1.820,
        "max_cos50": 0.99867, "bp_ratio": 0.05850, "ms1_height_ratio": 0.00215,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_5506", "retired_compound_id": "LCAT_MC_CMP_5503",
        "parent_feature_id": "LCAT_E_POS_0284", "parent_compound_id": "LCAT_E_CMP_0002",
        "parent_name": "Alcanox 240 / Oxidized Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphate]",
        "polarity": "Pos", "canonical_mz": 1325.90213, "delta_ppm": 1.591,
        "tail_rt_min": 14.599, "parent_rt_min": 13.854, "delta_rt_min": 0.745,
        "max_cos50": 0.99534, "bp_ratio": 0.18587, "ms1_height_ratio": 0.00264,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
    {
        "retired_feature_id": "LCAT_MC_POS_5507", "retired_compound_id": "LCAT_MC_CMP_5504",
        "parent_feature_id": "LCAT_E_POS_0284", "parent_compound_id": "LCAT_E_CMP_0002",
        "parent_name": "Alcanox 240 / Oxidized Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphate]",
        "polarity": "Pos", "canonical_mz": 1325.90218, "delta_ppm": 1.629,
        "tail_rt_min": 15.201, "parent_rt_min": 13.854, "delta_rt_min": 1.347,
        "max_cos50": 0.99813, "bp_ratio": 0.07835, "ms1_height_ratio": 0.00562,
        "containers": "Fisher", "n_retired_spectra": 1,
    },
]

# 2. Exact 23 high-cosine in-DB annotation propagations (15 Tier 1 + 8 Tier 2)
#    All promoted to Level_2b (InternalMS2Propagation), empty SMILES/InChIKey.
#    13 endogenous mimics -> WARN_QUANT_INTERFERENCE (14 features incl. co-eluting
#    [M-H2O+H]+ sibling LCAT_MC_POS_1512 in LCAT_MC_CMP_1439);
#    10 exogenous -> EXCLUDE_UNANNOTATED_LEACHABLE (strict Policy A2).
PROPAGATION_SPECS = [
    # --- Tier 1 (15 from Level_1 / Level_2a parents) ---
    # 7 Oleic acid continuous-bleed slices -> WARN_QUANT_INTERFERENCE
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1292", "compound_id": "LCAT_MC_CMP_1289",
        "parent_feature_id": "LCAT_MC_POS_0183", "parent_label": "FA 18:1 (Oleic acid [M-H2O+H]+)",
        "cos_gate": 0.98557, "ppm_diff": 1.395, "n_matched": 23,
        "formula": "C18H34O2", "adduct": "[M-H2O+H]+", "chemical_class": "endogenous_lipid_mimic_FA",
        "structural_name": "FA 18:1 (Oleic acid [M-H2O+H]+ continuous-bleed slice; endogenous lipid mimic)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1293", "compound_id": "LCAT_MC_CMP_1290",
        "parent_feature_id": "LCAT_MC_POS_0183", "parent_label": "FA 18:1 (Oleic acid [M-H2O+H]+)",
        "cos_gate": 0.96604, "ppm_diff": 1.244, "n_matched": 27,
        "formula": "C18H34O2", "adduct": "[M-H2O+H]+", "chemical_class": "endogenous_lipid_mimic_FA",
        "structural_name": "FA 18:1 (Oleic acid [M-H2O+H]+ continuous-bleed slice; endogenous lipid mimic)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1294", "compound_id": "LCAT_MC_CMP_1291",
        "parent_feature_id": "LCAT_MC_POS_0183", "parent_label": "FA 18:1 (Oleic acid [M-H2O+H]+)",
        "cos_gate": 0.98561, "ppm_diff": 1.056, "n_matched": 10,
        "formula": "C18H34O2", "adduct": "[M-H2O+H]+", "chemical_class": "endogenous_lipid_mimic_FA",
        "structural_name": "FA 18:1 (Oleic acid [M-H2O+H]+ continuous-bleed slice; endogenous lipid mimic)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1295", "compound_id": "LCAT_MC_CMP_1292",
        "parent_feature_id": "LCAT_MC_POS_0183", "parent_label": "FA 18:1 (Oleic acid [M-H2O+H]+)",
        "cos_gate": 0.98865, "ppm_diff": 0.980, "n_matched": 13,
        "formula": "C18H34O2", "adduct": "[M-H2O+H]+", "chemical_class": "endogenous_lipid_mimic_FA",
        "structural_name": "FA 18:1 (Oleic acid [M-H2O+H]+ continuous-bleed slice; endogenous lipid mimic)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1296", "compound_id": "LCAT_MC_CMP_1293",
        "parent_feature_id": "LCAT_MC_POS_0183", "parent_label": "FA 18:1 (Oleic acid [M-H2O+H]+)",
        "cos_gate": 0.98886, "ppm_diff": 0.905, "n_matched": 19,
        "formula": "C18H34O2", "adduct": "[M-H2O+H]+", "chemical_class": "endogenous_lipid_mimic_FA",
        "structural_name": "FA 18:1 (Oleic acid [M-H2O+H]+ continuous-bleed slice; endogenous lipid mimic)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1297", "compound_id": "LCAT_MC_CMP_1294",
        "parent_feature_id": "LCAT_MC_POS_0183", "parent_label": "FA 18:1 (Oleic acid [M-H2O+H]+)",
        "cos_gate": 0.98624, "ppm_diff": 0.905, "n_matched": 15,
        "formula": "C18H34O2", "adduct": "[M-H2O+H]+", "chemical_class": "endogenous_lipid_mimic_FA",
        "structural_name": "FA 18:1 (Oleic acid [M-H2O+H]+ continuous-bleed slice; endogenous lipid mimic)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1299", "compound_id": "LCAT_MC_CMP_1296",
        "parent_feature_id": "LCAT_MC_POS_0183", "parent_label": "FA 18:1 (Oleic acid [M-H2O+H]+)",
        "cos_gate": 0.99317, "ppm_diff": 0.565, "n_matched": 17,
        "formula": "C18H34O2", "adduct": "[M-H2O+H]+", "chemical_class": "endogenous_lipid_mimic_FA",
        "structural_name": "FA 18:1 (Oleic acid [M-H2O+H]+ continuous-bleed slice; endogenous lipid mimic)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    # 1 Eicosenamide bleed slice -> WARN_QUANT_INTERFERENCE
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1391", "compound_id": "LCAT_MC_CMP_1388",
        "parent_feature_id": "LCAT_E_POS_0662", "parent_label": "NAH 20:1 (Eicosenamide [M-NH3+H]+)",
        "cos_gate": 0.94139, "ppm_diff": 0.409, "n_matched": 24,
        "formula": "C20H39NO", "adduct": "[M-NH3+H]+", "chemical_class": "primary_fatty_amide_NAH",
        "structural_name": "NAH 20:1 (Eicosenamide, continuous-bleed slice)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    # 3 Erucamide features (+ co-eluting [M-H2O+H]+ sibling LCAT_MC_POS_1512 in LCAT_MC_CMP_1439) -> WARN_QUANT_INTERFERENCE
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1442", "compound_id": "LCAT_MC_CMP_1439",
        "parent_feature_id": "LCAT_E_POS_0219", "parent_label": "NAH 22:1 (Erucamide [M-NH3-H2O+H]+)",
        "cos_gate": 0.92860, "ppm_diff": 0.165, "n_matched": 17,
        "formula": "C22H43NO", "adduct": "[M-NH3-H2O+H]+", "chemical_class": "primary_fatty_amide_NAH",
        "structural_name": "NAH 22:1 (Erucamide, isomer / late-eluting slice)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
        "sibling_adducts": {"LCAT_MC_POS_1512": "[M-H2O+H]+"},
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1443", "compound_id": "LCAT_MC_CMP_1440",
        "parent_feature_id": "LCAT_E_POS_0219", "parent_label": "NAH 22:1 (Erucamide [M-NH3-H2O+H]+)",
        "cos_gate": 0.96816, "ppm_diff": 0.033, "n_matched": 17,
        "formula": "C22H43NO", "adduct": "[M-NH3-H2O+H]+", "chemical_class": "primary_fatty_amide_NAH",
        "structural_name": "NAH 22:1 (Erucamide, isomer / late-eluting slice)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1513", "compound_id": "LCAT_MC_CMP_1510",
        "parent_feature_id": "LCAT_MC_POS_1514", "parent_label": "NAH 22:1 (Erucamide [M-NH3+H]+)",
        "cos_gate": 0.99796, "ppm_diff": 0.031, "n_matched": 19,
        "formula": "C22H43NO", "adduct": "[M-NH3+H]+", "chemical_class": "endogenous_lipid_mimic_NAH",
        "structural_name": "NAH 22:1 (Erucamide, continuous-bleed slice)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    # 2 Docosatrienamide bleed slices -> WARN_QUANT_INTERFERENCE
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1560", "compound_id": "LCAT_MC_CMP_1557",
        "parent_feature_id": "LCAT_E_POS_0422", "parent_label": "NAH 22:3 (Docosatrienamide)",
        "cos_gate": 0.99558, "ppm_diff": 0.179, "n_matched": 35,
        "formula": "C22H39NO", "adduct": "[M+H]+", "chemical_class": "primary_fatty_amide_NAH",
        "structural_name": "NAH 22:3 (Docosatrienamide, continuous-bleed slice)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1561", "compound_id": "LCAT_MC_CMP_1558",
        "parent_feature_id": "LCAT_E_POS_0422", "parent_label": "NAH 22:3 (Docosatrienamide)",
        "cos_gate": 0.99262, "ppm_diff": 0.688, "n_matched": 19,
        "formula": "C22H39NO", "adduct": "[M+H]+", "chemical_class": "primary_fatty_amide_NAH",
        "structural_name": "NAH 22:3 (Docosatrienamide, continuous-bleed slice)",
        "is_mimic": True, "recommended_action": "WARN_QUANT_INTERFERENCE",
    },
    # 2 Tier 1 exogenous -> EXCLUDE_UNANNOTATED_LEACHABLE (Policy A2)
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_1720", "compound_id": "LCAT_MC_CMP_1717",
        "parent_feature_id": "LCAT_E_POS_0212", "parent_label": "BTAC-228 (Behentrimonium)",
        "cos_gate": 0.91887, "ppm_diff": 0.244, "n_matched": 5,
        "formula": "C25H54N+", "adduct": "[M]+", "chemical_class": "synthetic_surfactant",
        "structural_name": "BTAC-228 (Behentrimonium / Docosyltrimethylammonium cation isomer)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    {
        "tier": "Tier1_L1_L2a", "feature_id": "LCAT_MC_POS_2694", "compound_id": "LCAT_MC_CMP_2691",
        "parent_feature_id": "LCAT_E_POS_0254", "parent_label": "Oxidized Irgafos 168 [M-C4H8+H]+",
        "cos_gate": 0.95472, "ppm_diff": 0.823, "n_matched": 8,
        "formula": "C42H63O4P", "adduct": "[M-C4H8+H]+", "chemical_class": "plastic_stabilizer",
        "structural_name": "Oxidized Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphate] de-tert-butylated bleed slice",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    # --- Tier 2 (8 from Level_2b parents; all exogenous -> EXCLUDE_UNANNOTATED_LEACHABLE) ---
    {
        "tier": "Tier2_L2b", "feature_id": "LCAT_MC_POS_2159", "compound_id": "LCAT_MC_CMP_2156",
        "parent_feature_id": "LCAT_E_POS_0735", "parent_label": "Bis(2,4-di-tert-butylphenyl) hydrogen phosphate",
        "cos_gate": 0.99608, "ppm_diff": 0.000, "n_matched": 13,
        "formula": "C28H43O4P", "adduct": "[M+H]+", "chemical_class": "plastic_organophosphate_and_irgafos_antioxidant",
        "structural_name": "Bis(2,4-di-tert-butylphenyl) hydrogen phosphate (Irgafos 168 hydrolysis product, continuous-bleed slice)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    {
        "tier": "Tier2_L2b", "feature_id": "LCAT_MC_POS_4207", "compound_id": "LCAT_MC_CMP_4204",
        "parent_feature_id": "LCAT_E_POS_0735", "parent_label": "Bis(2,4-di-tert-butylphenyl) hydrogen phosphate",
        "cos_gate": 1.00000, "ppm_diff": 1.136, "n_matched": 24,
        "formula": "C28H43O4P", "adduct": "[M+H]+", "chemical_class": "plastic_organophosphate_and_irgafos_antioxidant",
        "structural_name": "Bis(2,4-di-tert-butylphenyl) hydrogen phosphate (Irgafos 168 hydrolysis product, continuous-bleed slice)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    {
        "tier": "Tier2_L2b", "feature_id": "LCAT_MC_POS_2812", "compound_id": "LCAT_MC_CMP_2809",
        "parent_feature_id": "LCAT_MC_POS_0954", "parent_label": "Erucyl erucamide",
        "cos_gate": 0.98467, "ppm_diff": 0.403, "n_matched": 35,
        "formula": "C44H85NO", "adduct": "[M+H]+", "chemical_class": "plastic_secondary_fatty_amide",
        "structural_name": "Erucyl erucamide (N-(13-docosenyl)-13-docosenamide, C44H85NO; late-eluting slice)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    {
        "tier": "Tier2_L2b", "feature_id": "LCAT_MC_POS_2859", "compound_id": "LCAT_MC_CMP_2856",
        "parent_feature_id": "LCAT_MC_POS_0971", "parent_label": "Sumilizer GP",
        "cos_gate": 0.98976, "ppm_diff": 0.015, "n_matched": 27,
        "formula": "C42H61O4P", "adduct": "[M+H]+", "chemical_class": "plastic_phosphite_antioxidant",
        "structural_name": "Sumilizer GP (C42H61O4P isomer)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    {
        "tier": "Tier2_L2b", "feature_id": "LCAT_MC_POS_4011", "compound_id": "LCAT_MC_CMP_4008",
        "parent_feature_id": "LCAT_MC_POS_0971", "parent_label": "Sumilizer GP",
        "cos_gate": 0.90572, "ppm_diff": 2.464, "n_matched": 15,
        "formula": "C42H61O4P", "adduct": "[M+H]+", "chemical_class": "plastic_phosphite_antioxidant",
        "structural_name": "Sumilizer GP (C42H61O4P isomer)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    {
        "tier": "Tier2_L2b", "feature_id": "LCAT_MC_POS_4455", "compound_id": "LCAT_MC_CMP_4452",
        "parent_feature_id": "LCAT_E_POS_0062", "parent_label": "Steareth-17",
        "cos_gate": 0.97144, "ppm_diff": 1.042, "n_matched": 10,
        "formula": "C52H106O18", "adduct": "[M+NH4]+", "chemical_class": "synthetic_surfactant_ethoxylate",
        "structural_name": "Steareth-17 (C18E17 fatty-alcohol ethoxylate, isomer)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    {
        "tier": "Tier2_L2b", "feature_id": "LCAT_MC_POS_4608", "compound_id": "LCAT_MC_CMP_4605",
        "parent_feature_id": "LCAT_E_POS_0053", "parent_label": "Steareth-18",
        "cos_gate": 0.92453, "ppm_diff": 0.638, "n_matched": 8,
        "formula": "C54H110O19", "adduct": "[M+NH4]+", "chemical_class": "synthetic_surfactant_ethoxylate",
        "structural_name": "Steareth-18 (C18E18 fatty-alcohol ethoxylate, isomer)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
    {
        "tier": "Tier2_L2b", "feature_id": "LCAT_MC_POS_4792", "compound_id": "LCAT_MC_CMP_4789",
        "parent_feature_id": "LCAT_E_POS_0048", "parent_label": "Steareth-19",
        "cos_gate": 0.94056, "ppm_diff": 1.805, "n_matched": 8,
        "formula": "C56H114O20", "adduct": "[M+NH4]+", "chemical_class": "synthetic_surfactant_ethoxylate",
        "structural_name": "Steareth-19 (C18E19 fatty-alcohol ethoxylate, isomer)",
        "is_mimic": False, "recommended_action": "EXCLUDE_UNANNOTATED_LEACHABLE",
    },
]

# 3A. Tier A: 71 Grade A features with false low-CE minority ms2_conflict_flag=1 (77 spectra)
TIER_A_CLEAR_SPECS = {
    "LCAT_E_POS_0050": ["LCAT_E_SPEC_00905", "LCAT_E_SPEC_00912"],
    "LCAT_E_POS_0052": ["LCAT_E_SPEC_00923", "LCAT_E_SPEC_00930"],
    "LCAT_E_POS_0088": ["LCAT_E_SPEC_01190", "LCAT_E_SPEC_01197"],
    "LCAT_E_POS_0099": ["LCAT_E_SPEC_01260", "LCAT_E_SPEC_01266"],
    "LCAT_E_POS_0172": ["LCAT_E_SPEC_01760", "LCAT_E_SPEC_01766"],
    "LCAT_E_POS_0182": ["LCAT_E_SPEC_01834", "LCAT_E_SPEC_01840"],
    "LCAT_E_POS_0214": ["LCAT_E_SPEC_01955"],
    "LCAT_E_POS_0395": ["LCAT_MC_SPEC_02039"],
    "LCAT_E_POS_0663": ["LCAT_E_SPEC_02410"],
    "LCAT_E_POS_0803": ["LCAT_MC_SPEC_01925"],
    "LCAT_E_POS_0887": ["LCAT_MC_SPEC_02198"],
    "LCAT_E_POS_0987": ["LCAT_MC_SPEC_01928"],
    "LCAT_MC_POS_0090": ["LCAT_MC_SPEC_08352"],
    "LCAT_MC_POS_0091": ["LCAT_MC_SPEC_00242"],
    "LCAT_MC_POS_0093": ["LCAT_MC_SPEC_00248"],
    "LCAT_MC_POS_0096": ["LCAT_MC_SPEC_00257"],
    "LCAT_MC_POS_0118": ["LCAT_MC_SPEC_00325"],
    "LCAT_MC_POS_0120": ["LCAT_MC_SPEC_00331"],
    "LCAT_MC_POS_0121": ["LCAT_MC_SPEC_05872"],
    "LCAT_MC_POS_0123": ["LCAT_MC_SPEC_00340"],
    "LCAT_MC_POS_0149": ["LCAT_MC_SPEC_00423"],
    "LCAT_MC_POS_0165": ["LCAT_MC_SPEC_00470"],
    "LCAT_MC_POS_0257": ["LCAT_MC_SPEC_00730"],
    "LCAT_MC_POS_0262": ["LCAT_MC_SPEC_00748"],
    "LCAT_MC_POS_0273": ["LCAT_MC_SPEC_00784"],
    "LCAT_MC_POS_0320": ["LCAT_MC_SPEC_00922"],
    "LCAT_MC_POS_0404": ["LCAT_MC_SPEC_01155"],
    "LCAT_MC_POS_0411": ["LCAT_MC_SPEC_01174"],
    "LCAT_MC_POS_0426": ["LCAT_MC_SPEC_01214"],
    "LCAT_MC_POS_0455": ["LCAT_MC_SPEC_01290"],
    "LCAT_MC_POS_0467": ["LCAT_MC_SPEC_01325"],
    "LCAT_MC_POS_0488": ["LCAT_MC_SPEC_01379"],
    "LCAT_MC_POS_0492": ["LCAT_MC_SPEC_01391"],
    "LCAT_MC_POS_0502": ["LCAT_MC_SPEC_01416"],
    "LCAT_MC_POS_0503": ["LCAT_MC_SPEC_01419"],
    "LCAT_MC_POS_0506": ["LCAT_MC_SPEC_01426"],
    "LCAT_MC_POS_0534": ["LCAT_MC_SPEC_01496"],
    "LCAT_MC_POS_0546": ["LCAT_MC_SPEC_01525"],
    "LCAT_MC_POS_0564": ["LCAT_MC_SPEC_01569"],
    "LCAT_MC_POS_0576": ["LCAT_MC_SPEC_01597"],
    "LCAT_MC_POS_0577": ["LCAT_MC_SPEC_01600"],
    "LCAT_MC_POS_0584": ["LCAT_MC_SPEC_01616"],
    "LCAT_MC_POS_0585": ["LCAT_MC_SPEC_01619"],
    "LCAT_MC_POS_0606": ["LCAT_MC_SPEC_01670"],
    "LCAT_MC_POS_0614": ["LCAT_MC_SPEC_01692"],
    "LCAT_MC_POS_0630": ["LCAT_MC_SPEC_01735"],
    "LCAT_MC_POS_0643": ["LCAT_MC_SPEC_01775"],
    "LCAT_MC_POS_0662": ["LCAT_MC_SPEC_01825"],
    "LCAT_MC_POS_0663": ["LCAT_MC_SPEC_01828"],
    "LCAT_MC_POS_0671": ["LCAT_MC_SPEC_01853"],
    "LCAT_MC_POS_0696": ["LCAT_MC_SPEC_01920"],
    "LCAT_MC_POS_0711": ["LCAT_MC_SPEC_01965"],
    "LCAT_MC_POS_0722": ["LCAT_MC_SPEC_01996"],
    "LCAT_MC_POS_0738": ["LCAT_MC_SPEC_02042"],
    "LCAT_MC_POS_0739": ["LCAT_MC_SPEC_02045"],
    "LCAT_MC_POS_0740": ["LCAT_MC_SPEC_02048"],
    "LCAT_MC_POS_0744": ["LCAT_MC_SPEC_02059"],
    "LCAT_MC_POS_0749": ["LCAT_MC_SPEC_02071"],
    "LCAT_MC_POS_0760": ["LCAT_MC_SPEC_02097"],
    "LCAT_MC_POS_0768": ["LCAT_MC_SPEC_02119"],
    "LCAT_MC_POS_0769": ["LCAT_MC_SPEC_02125"],
    "LCAT_MC_POS_0790": ["LCAT_MC_SPEC_02177"],
    "LCAT_MC_POS_0796": ["LCAT_MC_SPEC_06800"],
    "LCAT_MC_POS_0800": ["LCAT_MC_SPEC_02204"],
    "LCAT_MC_POS_0842": ["LCAT_MC_SPEC_02307"],
    "LCAT_MC_POS_0867": ["LCAT_MC_SPEC_02371"],
    "LCAT_MC_POS_0909": ["LCAT_MC_SPEC_02471"],
    "LCAT_MC_POS_0925": ["LCAT_MC_SPEC_06871"],
    "LCAT_MC_POS_0941": ["LCAT_MC_SPEC_02549"],
    "LCAT_MC_POS_0993": ["LCAT_MC_SPEC_02681"],
    "LCAT_MC_POS_2127": ["LCAT_MC_SPEC_04371"],
}

# 3B. Tier B: 2 B4_OffRT high-CE confirmed features with false low-CE vs high-CE conflicts (3 spectra)
TIER_B_CLEAR_SPECS = {
    "LCAT_MC_POS_0122": ["LCAT_MC_SPEC_08360"],
    "LCAT_MC_POS_0180": ["LCAT_MC_SPEC_00512", "LCAT_MC_SPEC_00513"],
}

# 4. Curated dual-polarity compound consolidations (preserve 100% of feature_ids,
#    re-parent Positive ion features onto canonical Negative compound_id, fix adducts,
#    retain Level_2b + EXCLUDE_UNANNOTATED_LEACHABLE per strict Policy A2)
DUAL_POLARITY_MERGE_SPECS = [
    {
        "surviving_compound_id": "LCAT_E_CMP_0144",
        "retired_compound_ids": ["LCAT_E_CMP_0112"],
        "expected_formula": "C39H60O8",
        "feature_adducts": {
            "LCAT_E_POS_0170": "[M+NH4]+",
            "LCAT_E_POS_0285": "[M+Na]+",
            "LCAT_E_POS_0341": "[M+K]+",
            "LCAT_E_POS_0801": "[M+ACN+NH4]+",
            "LCAT_E_POS_0921": "[M+H]+",
        },
        "annotation_source": "Manual_Hub26_50_SIRIUS6_v030;DualPolarity_MS2_GNPS2_v032",
        "merge_reason": "dual_polarity_coelution_5adduct_pos_ms2_gnps2",
        "rationale_note": (
            "[Dual-polarity merge LCAT_E_CMP_0112 -> LCAT_E_CMP_0144: 4-platform <=0.023 min co-elution, "
            "5-adduct <2.0 ppm fit to C39H60O8 ([M+NH4]+, [M+Na]+, [M+K]+, [M+ACN+NH4]+, [M+H]+), "
            "2-arm 4-tBu Pos MS2 ladder (657->601->545/527->489/471->433/415; 379->323->267; 219->163), "
            "and GNPS2 public-repository dual-polarity co-occurrence; retained as Level_2b "
            "EXCLUDE_UNANNOTATED_LEACHABLE per Policy A2]"
        ),
    },
    {
        "surviving_compound_id": "LCAT_E_CMP_0141",
        "retired_compound_ids": ["LCAT_E_CMP_0032", "LCAT_E_CMP_0037"],
        "expected_formula": "C56H84O10",
        "feature_adducts": {
            "LCAT_E_POS_0064": "[M+NH4]+",
            "LCAT_E_POS_0065": "[M+K]+",
            "LCAT_E_POS_0345": "[M+ACN+NH4]+",
            "LCAT_E_POS_0072": "[M+Na]+",
        },
        "annotation_source": "Manual_Hub26_50_SIRIUS6_v030;DualPolarity_MS2_GNPS2_v032",
        "merge_reason": "dual_polarity_coelution_4adduct_pos_ms2_gnps2",
        "rationale_note": (
            "[Dual-polarity merge LCAT_E_CMP_0032, LCAT_E_CMP_0037 -> LCAT_E_CMP_0141: co-eluting "
            "4-adduct <0.6 ppm fit to C56H84O10 ([M+NH4]+, [M+K]+, [M+ACN+NH4]+, [M+Na]+), "
            "3-arm hindered-phenol Pos MS2 isobutene cascade (749->693->637->581/563->527->471->415; 219->163), "
            "3-container provenance (Eppendorf;Fisher;Axygen), and GNPS2 public-repository dual-polarity "
            "co-occurrence; retained as Level_2b EXCLUDE_UNANNOTATED_LEACHABLE per Policy A2]"
        ),
    },
]

# 5. Curated compound rep_mz primary-ion fixes (legacy min-m/z picked a Grade D unannotated ion)
CURATED_REP_MZ_OVERRIDES = {
    "LCAT_E_CMP_0042": "LCAT_E_POS_0079",  # Metilox: Grade A [M+NH4]+ 310.23738 (was Grade D [M+?]+ 253.21623)
}


def clean_str(v):
    if v is None:
        return ""
    if isinstance(v, float) and math.isnan(v):
        return ""
    s = str(v).strip()
    return "" if s.lower() in BAD_STRS else s


def calc_formula_exact_mass(f):
    s = clean_str(f)
    if not s:
        return np.nan
    chg = 1 if s.endswith("+") else (-1 if s.endswith("-") else 0)
    if chg:
        s = s[:-1]
    toks = re.findall(r"([A-Z][a-z]?)(\d*)", s)
    if not toks or "".join(a + b for a, b in toks) != s:
        return np.nan
    m = 0.0
    for el, cnt in toks:
        if el not in ATOM_MASS:
            return np.nan
        m += ATOM_MASS[el] * (int(cnt) if cnt else 1)
    return m - chg * ATOM_MASS["e"]


def verify_curated_adduct_ppm(formula, adduct, obs_mz, max_ppm=10.0):
    nm = calc_formula_exact_mass(formula)
    if formula.endswith("+") and adduct == "[M]+":
        theo = nm
    else:
        mult, delta, z = ADDUCT_SPEC_MAP[adduct]
        theo = (mult * nm + delta) / z
    ppm = (obs_mz - theo) / theo * 1e6
    assert abs(ppm) <= max_ppm, (
        f"Curated adduct mass error >{max_ppm} ppm: {formula} {adduct} "
        f"obs={obs_mz:.5f} theo={theo:.5f} ({ppm:+.2f} ppm)"
    )
    return round(ppm, 2)


def ensure_v031_frozen_snapshot():
    """Ensure immutable sanitized v0.3.1 SQLite + Quarantine MSP exist in gitignored snapshot cache."""
    V031_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    snap_sql = V031_CACHE_DIR / "lipid_cat_v0.3.1.sqlite"
    snap_sum = V031_CACHE_DIR / "build_summary_v0.3.1.json"
    snap_qmsp = V031_CACHE_DIR / "LipidCAT_v0.3.1_Quarantine_RingingArtifacts.msp"

    for snap, src in [
        (snap_sql, REF_DB_ROOT / "lipid_cat_v0.3.1.sqlite"),
        (snap_sum, REF_DB_ROOT / "build_summary_v0.3.1.json"),
        (snap_qmsp, LIBS_DIR / "LipidCAT_v0.3.1_Quarantine_RingingArtifacts.msp"),
    ]:
        if not snap.exists():
            if not src.exists():
                raise FileNotFoundError(
                    f"Frozen v0.3.1 snapshot missing ({snap}) and source ({src}) no longer in ref_db/"
                )
            shutil.copy2(src, snap)
            print(f"Cached frozen v0.3.1 snapshot -> {snap}", flush=True)

    return snap_sql, snap_qmsp


def _load_epp_blank_fc_lookup():
    """Load measured same-day blank fold-changes for Eppendorf features (commit 794addb parity)."""
    ep_root = REPO_ROOT / "processed_data" / "exploration"
    paths = {
        "np": ep_root / "02_multi_inst_eppendorf/audit/newly_discovered_pos_ge3_platforms.csv",
        "nn": ep_root / "02_multi_inst_eppendorf/audit/newly_discovered_neg_ge3_platforms.csv",
        "qep": ep_root / "02_multi_inst_eppendorf/qehf/stageB_full/qehf_pos_aligned_ms1.parquet",
        "qen": ep_root / "02_multi_inst_eppendorf/qehf/stageB_full/qehf_neg_aligned_ms1.parquet",
        "br": ep_root / "01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet",
        "agn": ep_root / "02_multi_inst_eppendorf/agilent/step2_ms1/agilent_neg_aligned_ms1.parquet",
    }
    if not all(p.exists() for p in paths.values()):
        return None

    def _prep(df, mz_c, rt_c, fc_cs):
        s = df[[mz_c, rt_c] + fc_cs].copy()
        s["_fc"] = s[fc_cs].max(axis=1, skipna=True)
        s = s[s["_fc"].notna() & (s["_fc"] > 0)].sort_values(mz_c).reset_index(drop=True)
        return s[mz_c].values, s[rt_c].values, s["_fc"].values

    def _prep_new(df, rt_c, c1, c2):
        s = df[["mz", rt_c, c1, c2]].copy().sort_values("mz").reset_index(drop=True)
        return s["mz"].values, s[rt_c].values, s[c1].values, s[c2].values

    return {
        "np": _prep_new(pd.read_csv(paths["np"]), "bruker_rt", "qehf_max_fc", "bruker_fc_e27"),
        "nn": _prep_new(pd.read_csv(paths["nn"]), "qehf_rt", "qehf_max_fc", "agilent_fc_e27"),
        "qep": _prep(pd.read_parquet(paths["qep"]), "mz", "rt_min", ["max_fc_vs_blk"]),
        "qen": _prep(pd.read_parquet(paths["qen"]), "mz", "rt_min", ["max_fc_vs_blk"]),
        "br": _prep(pd.read_parquet(paths["br"]), "mz", "rt_min", ["FC_E27_4uL_vs_Blk", "FC_E30_4uL_vs_Blk", "FC_E27n30_vs_Blk"]),
        "agn": _prep(pd.read_parquet(paths["agn"]), "mz", "rt_min", ["FC_E27_vs_SameDayMar12Blk", "FC_E30_vs_SameDayMar12Blk"]),
    }


def _lookup_epp_fc(epp_idx, f):
    if epp_idx is None:
        return np.nan
    pol = clean_str(f["polarity"])
    mz = float(f["canonical_mz"])
    crt = float(f["canonical_rt_dionex_min"])
    rt_qe = float(f["rt_qehf_min"]) if pd.notna(f.get("rt_qehf_min")) else crt
    rt_br = float(f["rt_bruker_min"]) if pd.notna(f.get("rt_bruker_min")) else crt
    rt_ag = float(f["rt_agilent_min"]) if pd.notna(f.get("rt_agilent_min")) else np.nan
    is_paper = bool(clean_str(f.get("paper_id")))

    def _scan_new(idx, rt, ppm=18.0, rt_tol=0.50):
        mzs, rts, fc1, fc2 = idx
        tol = mz * ppm * 1e-6
        lo, hi = np.searchsorted(mzs, mz - tol, "left"), np.searchsorted(mzs, mz + tol, "right")
        best = (1e9, np.nan, np.nan)
        for k in range(lo, hi):
            drt = abs(rts[k] - rt)
            if drt <= rt_tol:
                sc = drt * 20.0 + abs(mzs[k] - mz) / mz * 1e6
                if sc < best[0]:
                    best = (sc, fc1[k], fc2[k])
        return best[1], best[2]

    def _scan_ms1(idx, rt, ppm=15.0, rt_tol=0.50):
        if pd.isna(rt):
            return np.nan
        mzs, rts, fcs = idx
        tol = mz * ppm * 1e-6
        lo, hi = np.searchsorted(mzs, mz - tol, "left"), np.searchsorted(mzs, mz + tol, "right")
        best_sc, best_fc = 1e9, np.nan
        for k in range(lo, hi):
            drt = abs(rts[k] - rt)
            if drt <= rt_tol:
                sc = drt * 20.0 + abs(mzs[k] - mz) / mz * 1e6
                if sc < best_sc:
                    best_sc, best_fc = sc, fcs[k]
        return best_fc

    fc_qe_a, fc_alt_a = (np.nan, np.nan)
    if not is_paper:
        fc_qe_a, fc_alt_a = _scan_new(epp_idx["np"] if pol == "Pos" else epp_idx["nn"], rt_br if pol == "Pos" else rt_qe)
    fc_qe_m = _scan_ms1(epp_idx["qep"] if pol == "Pos" else epp_idx["qen"], rt_qe)
    fc_br_m = _scan_ms1(epp_idx["br"], rt_br) if pol == "Pos" else np.nan
    fc_ag_m = _scan_ms1(epp_idx["agn"], rt_ag, 15.0, 0.60) if pol == "Neg" else np.nan

    fc_qe = fc_qe_a if pd.notna(fc_qe_a) else fc_qe_m
    fc_alt = fc_alt_a if pd.notna(fc_alt_a) else (fc_br_m if pol == "Pos" else fc_ag_m)
    for cand in (fc_qe, fc_alt, fc_qe_m, fc_br_m if pol == "Pos" else fc_ag_m):
        if pd.notna(cand) and float(cand) >= 2.0:
            return round(float(cand), 2)
    return np.nan


def load_baseline_sqlite(snap_sql: Path):
    conn = sqlite3.connect(f"file:{snap_sql}?mode=ro", uri=True)
    comp_df = pd.read_sql_query("SELECT * FROM compounds", conn)
    feat_df = pd.read_sql_query("SELECT * FROM features", conn)
    spec_df = pd.read_sql_query("SELECT * FROM spectra", conn)
    quar_df = pd.read_sql_query("SELECT * FROM quarantine_artifacts", conn)
    fce_df = pd.read_sql_query("SELECT * FROM feature_container_evidence", conn)
    l1_df = pd.read_sql_query("SELECT * FROM level1_authentic_standards", conn)
    conn.close()
    return comp_df, feat_df, spec_df, quar_df, fce_df, l1_df


def recompute_feature_spectral_stats(feat_records, spec_df):
    specs_by_fid = defaultdict(list)
    for idx, r in spec_df.iterrows():
        specs_by_fid[r["feature_id"]].append((idx, r))

    spec_df["is_primary_representative"] = 0

    for fid, f in feat_records.items():
        slist = specs_by_fid.get(fid, [])
        n_tot = len(slist)
        ahigh = [x for x in slist if x[1]["quality_tier"] == "A_High"]
        core = [x for x in ahigh if not bool(x[1]["ms2_conflict_flag"])]
        ext = [x for x in slist if x[1]["quality_tier"] in EXTENDED_TIERS]

        f["n_spectra_total"] = n_tot
        f["n_spectra_AHigh"] = len(ahigh)
        f["n_spectra_core_AHigh"] = len(core)
        f["n_spectra_extended"] = len(ext)
        f["ms2_conflict_flag"] = 1 if any(bool(x[1]["ms2_conflict_flag"]) for x in slist) else 0

        if not slist:
            f["best_ms2_tier"] = "None"
        else:
            f["best_ms2_tier"] = max((x[1]["quality_tier"] for x in slist), key=lambda t: TIER_RANK.get(t, -1))

        usable = [x for x in ext if not bool(x[1]["ms2_conflict_flag"])]
        if usable:
            rep_idx, _ = sorted(
                usable,
                key=lambda x: (
                    -TIER_RANK.get(x[1]["quality_tier"], -1),
                    0 if "Orbitrap" in clean_str(x[1]["analyzer_type"]) else 1,
                    0 if ("40" in clean_str(x[1]["collision_energy"]) or "35" in clean_str(x[1]["collision_energy"])) else 1,
                    -(int(x[1]["n_non_prec_gt5pct"]) if pd.notna(x[1]["n_non_prec_gt5pct"]) else 0),
                    -(float(x[1]["ms2_snr"]) if pd.notna(x[1]["ms2_snr"]) else 0.0),
                ),
            )[0]
            spec_df.at[rep_idx, "is_primary_representative"] = 1

        if len(core) >= 1:
            core_plats = {clean_str(x[1]["instrument"]) for x in core}
            if len(core_plats) >= 2:
                f["quality_grade"] = "A"
                f["library_role"] = "PRIMARY_MS2_CORE"
                f["candidate_substatus"] = "Primary_Core_GradeA_MultiPlat"
            else:
                f["quality_grade"] = "B"
                f["library_role"] = "PRIMARY_MS2_CORE"
                f["candidate_substatus"] = "Primary_Core_GradeB_SinglePlatHigh"
        elif len(ext) >= 1:
            f["quality_grade"] = "C"
            f["library_role"] = "PRIMARY_MS2_EXTENDED"
            f["candidate_substatus"] = "Primary_Extended_GradeC_Caveat"
        else:
            f["quality_grade"] = "D"
            f["library_role"] = "CANDIDATE_MS1_POOL"
            f["candidate_substatus"] = "C_LowSignal_Only" if n_tot > 0 else "MS1_Only"


def _prep_ms2_vec(peaks_arr, pmz, no_prec=True, min_mz=50.0):
    if len(peaks_arr) == 0:
        return None
    mzs, ints = peaks_arr[:, 0], peaks_arr[:, 1]
    m = mzs >= min_mz
    if no_prec:
        d = mzs - pmz
        m = m & ((d < -0.5) | (d > 2.5))
    sm, si = mzs[m], ints[m]
    if len(si) == 0 or si.max() <= 0:
        return None
    si = si / si.max()
    nrm = float(np.linalg.norm(si))
    if nrm <= 0:
        return None
    order = np.argsort(sm)
    return sm[order], si[order] / nrm


def _fast_ms2_cos(va, vb, tol=0.01):
    if va is None or vb is None:
        return 0.0
    ma, ia = va
    mb, ib = vb
    na, nb = len(ma), len(mb)
    pairs = []
    j0 = 0
    for a in range(na):
        x = ma[a]
        while j0 < nb and mb[j0] < x - tol:
            j0 += 1
        j = j0
        while j < nb and mb[j] <= x + tol:
            pairs.append((float(ia[a] * ib[j]), a, j))
            j += 1
    if not pairs:
        return 0.0
    pairs.sort(reverse=True)
    ua, ub, dot = set(), set(), 0.0
    for pr, a, b in pairs:
        if a not in ua and b not in ub:
            ua.add(a)
            ub.add(b)
            dot += pr
    return min(1.0, dot)


def _join_ordered_unique(values, order=None):
    seen = set()
    items = []
    for raw in values:
        for tok in clean_str(raw).split(";"):
            t = tok.strip()
            if t and t not in seen:
                seen.add(t)
                items.append(t)
    if order is not None:
        order_idx = {v: i for i, v in enumerate(order)}
        items.sort(key=lambda x: (order_idx.get(x, 999), x))
    else:
        items.sort()
    return ";".join(items)


def _recompute_fce_ms2_for_features(fids, feat_records, spec_df, fce_map):
    specs_by_fid_df = {fid: grp for fid, grp in spec_df[spec_df["feature_id"].isin(fids)].groupby("feature_id")}
    for fid in sorted(fids):
        grp = specs_by_fid_df.get(fid)
        for cname in [c.strip() for c in clean_str(feat_records[fid]["containers_list"]).split(";") if c.strip()]:
            fce = fce_map[(fid, cname)]
            if grp is not None:
                c_grp = grp[grp["containers_list"].astype(str).str.contains(cname, na=False)]
                c_core = c_grp[(c_grp["quality_tier"] == "A_High") & (~c_grp["ms2_conflict_flag"].astype(bool))]
                c_ext = c_grp[c_grp["quality_tier"].isin(EXTENDED_TIERS)]
                fce["has_ms2"] = 1 if len(c_ext) > 0 else 0
                if len(c_core) > 0 and c_core["instrument"].nunique() >= 2:
                    fce["best_ms2_grade_in_container"] = "A"
                elif len(c_core) > 0:
                    fce["best_ms2_grade_in_container"] = "B"
                elif len(c_ext) > 0:
                    fce["best_ms2_grade_in_container"] = "C"
                else:
                    fce["best_ms2_grade_in_container"] = "D"
            else:
                fce["has_ms2"] = 0
                fce["best_ms2_grade_in_container"] = "D"


def consolidate_rt_free_same_ions(
    comp_records,
    feat_records,
    spec_df,
    fce_map,
    manifest_csv=ION_MERGE_MANIFEST_CSV,
    cos_threshold=0.70,
    same_peak_drt_min=0.25,
    mz_tol_da=0.01,
):
    """Merge multi-RT duplicate features representing the same exact ion structure.

    Scope & safety gate:
      - Exact-structure compounds only (non-empty SMILES -> canonical RDKit InChIKey-14;
        excludes generic family names and empty-SMILES entries).
      - Grouped by (rdkit_inchikey14, polarity, adduct).
      - MS/MS-bearing pairs (both grade != 'D') connect iff:
          max_cos(tol=0.01 Da, min_mz=50, no_prec=True) >= 0.70  OR  |dRT| <= 0.25 min.
      - Grade D pairs connect iff |dRT| <= 0.25 min OR their compound is already merged
        into the partner's compound via an MS/MS-confirmed ion.
      - All child spectra, FCE rows, paper IDs, and sibling adduct features are cleanly
        re-pointed and deduplicated; empty orphaned compounds are retired.
      - Writes public manifest `v0_3_2_rt_free_ion_merge_manifest.csv` with 0 internal leaks.
    """
    # Compute family-name guard (same definition as build_web_bundle.py) & canonical RDKit InChIKey-14
    name_counts = defaultdict(int)
    for c in comp_records.values():
        nm = clean_str(c.get("structural_name", ""))
        if nm:
            name_counts[nm] += 1

    cid_ik14 = {}
    for cid, c in comp_records.items():
        smi = clean_str(c.get("smiles", ""))
        nm = clean_str(c.get("structural_name", ""))
        is_fam = bool(nm and name_counts[nm] >= 3 and clean_str(c.get("schymanski_level", "")) == "Level_3")
        if not smi or is_fam:
            cid_ik14[cid] = ""
            continue
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid RDKit SMILES on {cid}: {smi}"
        cid_ik14[cid] = inchi.MolToInchiKey(mol)[:14]

    # Pre-parse usable (non-C_LowSignal) spectra vectors per feature for 0.01 Da cosine gate
    ext_vecs_by_fid = defaultdict(list)
    for _, s in spec_df.iterrows():
        if clean_str(s["quality_tier"]) == "C_LowSignal":
            continue
        fid = s["feature_id"]
        if fid not in feat_records:
            continue
        pks = json.loads(s["peaks_json"])
        if not pks:
            continue
        arr = np.array(pks, dtype=np.float64)
        v = _prep_ms2_vec(arr, float(feat_records[fid]["canonical_mz"]), no_prec=True, min_mz=50.0)
        if v is not None:
            ext_vecs_by_fid[fid].append(v)

    def pair_max_cos(f1, f2):
        v1s = ext_vecs_by_fid.get(f1, [])
        v2s = ext_vecs_by_fid.get(f2, [])
        if not v1s or not v2s:
            return None
        best = 0.0
        for va in v1s:
            for vb in v2s:
                c = _fast_ms2_cos(va, vb, tol=mz_tol_da)
                if c > best:
                    best = c
        return best

    # Group all features on exact-structure compounds by (rdkit_ik14, polarity, adduct)
    groups = defaultdict(list)
    feats_by_cid_pre = defaultdict(list)
    for fid, f in feat_records.items():
        feats_by_cid_pre[f["compound_id"]].append(fid)
        ik14 = cid_ik14.get(f["compound_id"], "")
        if ik14:
            groups[(ik14, f["polarity"], clean_str(f["adduct"]))].append(fid)

    def pick_survivor(comp_fids):
        rts = [float(feat_records[fid]["canonical_rt_dionex_min"]) for fid in comp_fids]
        span = max(rts) - min(rts)

        def key(fid):
            f = feat_records[fid]
            return (
                0 if fid.startswith("LCAT_E_") else 1,
                0 if bool(f["in_original_paper"]) else 1,
                -GRADE_RANK.get(clean_str(f["quality_grade"]), 0),
                float(f["canonical_rt_dionex_min"]) if span > 0.30 else 0.0,
                -int(f["n_spectra_total"]),
                -len(feats_by_cid_pre[f["compound_id"]]),
                float(f["canonical_rt_dionex_min"]),
                fid,
            )

        return sorted(comp_fids, key=key)[0]

    # Pass 1: Build connected components for MS/MS-bearing features + same-peak Grade D pairs
    planned_merges = []  # list of (ik14, pol, add, survivor_fid, retired_fids, edge_info)
    excluded_groups = []
    compound_merge_links = {}  # retired_cid -> surviving_cid from Pass 1

    # First evaluate all groups where at least two MS/MS-bearing features or same-peak Grade D exist
    deferred_grade_d_groups = []
    for (ik14, pol, add), fids in sorted(groups.items()):
        if len(fids) < 2:
            continue
        fids = sorted(fids)
        adj = {fid: {} for fid in fids}  # fid -> {other: (cos_or_none, drt, reason)}
        has_grade_d_far = False
        for i in range(len(fids)):
            for j in range(i + 1, len(fids)):
                u, v = fids[i], fids[j]
                fu, fv = feat_records[u], feat_records[v]
                drt = abs(float(fu["canonical_rt_dionex_min"]) - float(fv["canonical_rt_dionex_min"]))
                gu, gv = clean_str(fu["quality_grade"]), clean_str(fv["quality_grade"])
                if gu != "D" and gv != "D":
                    cos_val = pair_max_cos(u, v)
                    if cos_val is not None and cos_val >= cos_threshold:
                        adj[u][v] = (cos_val, drt, "same_ik14_ms2_consistent")
                        adj[v][u] = (cos_val, drt, "same_ik14_ms2_consistent")
                    elif drt <= same_peak_drt_min:
                        adj[u][v] = (cos_val, drt, "same_ik14_same_peak_rt")
                        adj[v][u] = (cos_val, drt, "same_ik14_same_peak_rt")
                else:
                    if drt <= same_peak_drt_min:
                        adj[u][v] = (None, drt, "same_ik14_grade_d_same_peak")
                        adj[v][u] = (None, drt, "same_ik14_grade_d_same_peak")
                    else:
                        has_grade_d_far = True

        # Extract connected components
        visited = set()
        group_merged_any = False
        for fid in fids:
            if fid in visited:
                continue
            comp = []
            stack = [fid]
            visited.add(fid)
            while stack:
                cur = stack.pop()
                comp.append(cur)
                for nxt in adj[cur]:
                    if nxt not in visited:
                        visited.add(nxt)
                        stack.append(nxt)
            if len(comp) >= 2:
                group_merged_any = True
                surv = pick_survivor(comp)
                rets = sorted([x for x in comp if x != surv], key=lambda x: (float(feat_records[x]["canonical_rt_dionex_min"]), x))
                scid = feat_records[surv]["compound_id"]
                for rf in rets:
                    rcid = feat_records[rf]["compound_id"]
                    if rcid != scid:
                        compound_merge_links[rcid] = scid
                planned_merges.append((ik14, pol, add, surv, rets, adj))

        if has_grade_d_far:
            deferred_grade_d_groups.append((ik14, pol, add, fids))
        elif not group_merged_any:
            # Record excluded multi-RT group that failed the safety gate (e.g. PDMS MD7M)
            pair_notes = []
            for i in range(len(fids)):
                for j in range(i + 1, len(fids)):
                    u, v = fids[i], fids[j]
                    cval = pair_max_cos(u, v)
                    drt = abs(float(feat_records[u]["canonical_rt_dionex_min"]) - float(feat_records[v]["canonical_rt_dionex_min"]))
                    pair_notes.append({"f1": u, "f2": v, "cos": None if cval is None else round(cval, 4), "drt": round(drt, 3)})
            excluded_groups.append({
                "ik14": ik14,
                "polarity": pol,
                "adduct": add,
                "structural_name": clean_str(comp_records[feat_records[fids[0]]["compound_id"]]["structural_name"]),
                "feature_ids": fids,
                "pairs": pair_notes,
            })

    # Pass 2: Handle Grade D sibling adduct collisions whose compound is already being merged into partner's compound
    already_retired = {rf for _, _, _, _, rets, _ in planned_merges for rf in rets}
    for ik14, pol, add, fids in deferred_grade_d_groups:
        rem = [f for f in fids if f not in already_retired]
        if len(rem) < 2:
            continue
        by_target_cid = defaultdict(list)
        for fid in rem:
            cid = feat_records[fid]["compound_id"]
            tgt = compound_merge_links.get(cid, cid)
            by_target_cid[tgt].append(fid)
        for tgt_cid, cfids in by_target_cid.items():
            if len(cfids) < 2:
                continue
            surv = pick_survivor(cfids)
            rets = sorted([x for x in cfids if x != surv], key=lambda x: (float(feat_records[x]["canonical_rt_dionex_min"]), x))
            adj = {surv: {}}
            for rf in rets:
                drt = abs(float(feat_records[surv]["canonical_rt_dionex_min"]) - float(feat_records[rf]["canonical_rt_dionex_min"]))
                adj[surv][rf] = (None, drt, "same_ik14_grade_d_sibling_adduct")
                adj[rf] = {surv: (None, drt, "same_ik14_grade_d_sibling_adduct")}
                already_retired.add(rf)
            planned_merges.append((ik14, pol, add, surv, rets, adj))

    # Execute planned feature merges cleanly
    manifest_rows = []
    retired_to_surv_feat = {}
    retired_to_surv_cmp = {}
    surv_to_retired_feats = defaultdict(list)
    surv_cmp_notes = defaultdict(list)
    touched_fids = set()
    touched_cids = set()
    n_moved_spectra_total = 0

    for ik14, pol, add, surv_fid, ret_fids, adj in planned_merges:
        sf = feat_records[surv_fid]
        scid = sf["compound_id"]
        sc = comp_records[scid]
        surv_rt = float(sf["canonical_rt_dionex_min"])
        surv_mz = float(sf["canonical_mz"])
        touched_fids.add(surv_fid)
        touched_cids.add(scid)

        # Accumulate metadata across survivor + retired features
        all_group_feats = [sf] + [feat_records[rf] for rf in ret_fids]
        sf["paper_id"] = _join_ordered_unique([x.get("paper_id", "") for x in all_group_feats])
        sf["in_original_paper"] = 1 if any(bool(x.get("in_original_paper", 0)) for x in all_group_feats) else 0
        sf["paper_containers"] = _join_ordered_unique([x.get("paper_containers", "") for x in all_group_feats], CONTAINER_ORDER)
        sf["solvent_overlap_flag"] = 1 if any(bool(x.get("solvent_overlap_flag", 0)) for x in all_group_feats) else 0
        sf["solvent_overlap_source"] = _join_ordered_unique([x.get("solvent_overlap_source", "") for x in all_group_feats])
        sf["blank_evidence_tier"] = max(
            (clean_str(x.get("blank_evidence_tier", "")) for x in all_group_feats),
            key=lambda t: BLANK_TIER_PRECEDENCE.get(t, 0),
        )
        sf["confidence_tier"] = max(
            (clean_str(x.get("confidence_tier", "")) for x in all_group_feats),
            key=lambda t: CONFIDENCE_TIER_PRECEDENCE.get(t, 0),
        )
        sf["elution_profile"] = (
            "continuous_bleed"
            if any(clean_str(x.get("elution_profile", "")) == "continuous_bleed" for x in all_group_feats)
            else "chromatographic_peak"
        )

        # Merge FCE rows per (surv_fid, container)
        ret_desc_parts = []
        for rf_id in ret_fids:
            rf = feat_records[rf_id]
            rcid = rf["compound_id"]
            ret_rt = float(rf["canonical_rt_dionex_min"])
            retired_to_surv_feat[rf_id] = surv_fid
            surv_to_retired_feats[surv_fid].append(rf_id)
            if rcid != scid:
                retired_to_surv_cmp[rcid] = scid

            # Compute direct cosine vs survivor (and determine clean merge_reason)
            direct_cos = pair_max_cos(surv_fid, rf_id)
            if rf_id in adj.get(surv_fid, {}):
                _, _, m_reason = adj[surv_fid][rf_id]
            else:
                # Linked via chained <=0.25 min intermediate (e.g. PDMS MD6M 0463-2756-2755)
                m_reason = "same_ik14_same_peak_rt_chained"

            # Re-point child spectra
            sp_mask = spec_df["feature_id"] == rf_id
            n_moved = int(sp_mask.sum())
            if n_moved > 0:
                spec_df.loc[sp_mask, "feature_id"] = surv_fid
                spec_df.loc[sp_mask, "precursor_mz"] = surv_mz
                obs_mzs = spec_df.loc[sp_mask, "obs_prec_mz"].astype(float)
                spec_df.loc[sp_mask, "prec_offset_ppm"] = ((obs_mzs - surv_mz) / surv_mz * 1e6).round(2)
            n_moved_spectra_total += n_moved

            # Merge FCE rows for this retired feature into surv_fid
            rf_fce_keys = [k for k in list(fce_map.keys()) if k[0] == rf_id]
            for k in rf_fce_keys:
                _, cname = k
                r_fce = fce_map.pop(k)
                s_key = (surv_fid, cname)
                if s_key not in fce_map:
                    r_fce["feature_id"] = surv_fid
                    fce_map[s_key] = r_fce
                else:
                    s_fce = fce_map[s_key]
                    s_fce["in_container_paper"] = max(int(bool(s_fce["in_container_paper"])), int(bool(r_fce["in_container_paper"])))
                    s_fce["container_paper_id"] = _join_ordered_unique([s_fce.get("container_paper_id", ""), r_fce.get("container_paper_id", "")])
                    merged_plats = _join_ordered_unique([s_fce.get("platforms_in_container", ""), r_fce.get("platforms_in_container", "")], PLATFORM_ORDER)
                    s_fce["platforms_in_container"] = merged_plats
                    s_fce["n_platforms_in_container"] = len([p for p in merged_plats.split(";") if p])
                    fcs = [float(v) for v in (s_fce.get("blank_fc"), r_fce.get("blank_fc")) if pd.notna(v)]
                    s_fce["blank_fc"] = max(fcs) if fcs else np.nan
                    reps = [int(v) for v in (s_fce.get("n_replicates"), r_fce.get("n_replicates")) if pd.notna(v)]
                    s_fce["n_replicates"] = max(reps) if reps else 0
                    s_fce["blank_coverage"] = max(
                        (clean_str(s_fce.get("blank_coverage", "")), clean_str(r_fce.get("blank_coverage", ""))),
                        key=lambda t: BLANK_COVERAGE_PRECEDENCE.get(t, 0),
                    )
                    s_fce["has_ms2"] = max(int(bool(s_fce["has_ms2"])), int(bool(r_fce["has_ms2"])))
                    s_fce["best_ms2_grade_in_container"] = max(
                        (clean_str(s_fce["best_ms2_grade_in_container"]), clean_str(r_fce["best_ms2_grade_in_container"])),
                        key=lambda g: GRADE_RANK.get(g, 0),
                    )

            # Remove retired feature record
            del feat_records[rf_id]

            # Build provenance snippet
            if direct_cos is not None:
                ret_desc_parts.append(f"{rf_id} ({ret_rt:.2f} min, cos={direct_cos:.3f})")
            else:
                ret_desc_parts.append(f"{rf_id} ({ret_rt:.2f} min, Grade D)")

            manifest_rows.append({
                "retired_feature_id": rf_id,
                "retired_compound_id": rcid,
                "surviving_feature_id": surv_fid,
                "surviving_compound_id": scid,
                "structural_name": clean_str(sc["structural_name"]),
                "polarity": pol,
                "adduct": add,
                "retired_rt_min": round(ret_rt, 3),
                "surviving_rt_min": round(surv_rt, 3),
                "max_ms2_cos": round(direct_cos, 4) if direct_cos is not None else np.nan,
                "merge_reason": m_reason,
                "n_moved_spectra": n_moved,
            })

        # Update surviving feature containers_list, platforms_list, and annotation_rationale
        surv_containers = _join_ordered_unique([c for (fid_k, c) in fce_map.keys() if fid_k == surv_fid], CONTAINER_ORDER)
        sf["containers_list"] = surv_containers
        sf["n_containers"] = len([c for c in surv_containers.split(";") if c])
        sf["is_cross_container"] = 1 if sf["n_containers"] >= 2 else 0

        sp_insts = spec_df.loc[spec_df["feature_id"] == surv_fid, "instrument"].tolist()
        fce_plats = [fce_map[(fid_k, c)].get("platforms_in_container", "") for (fid_k, c) in fce_map.keys() if fid_k == surv_fid]
        surv_plats = _join_ordered_unique([x.get("platforms_list", "") for x in all_group_feats] + sp_insts + fce_plats, PLATFORM_ORDER)
        sf["platforms_list"] = surv_plats
        sf["n_platforms_detected"] = len([p for p in surv_plats.split(";") if p])

        merge_note = f"[RT-free same-ion merge: consolidated {', '.join(ret_desc_parts)} into {surv_fid} ({surv_rt:.2f} min)]"
        assert INTERNAL.search(merge_note) is None, f"INTERNAL regex hit in merge note: {merge_note}"
        base_rat = clean_str(sf.get("annotation_rationale", ""))
        sf["annotation_rationale"] = f"{base_rat} {merge_note}".strip()
        surv_cmp_notes[scid].append(f"{surv_fid}<-{','.join(ret_fids)}")

    # Consolidate sibling adduct features from retired compounds -> surviving compounds
    moved_siblings = []
    for fid, f in list(feat_records.items()):
        cid = f["compound_id"]
        if cid in retired_to_surv_cmp:
            scid = retired_to_surv_cmp[cid]
            f["compound_id"] = scid
            moved_siblings.append({"feature_id": fid, "old_compound_id": cid, "new_compound_id": scid, "adduct": clean_str(f["adduct"]), "grade": clean_str(f["quality_grade"])})
            touched_cids.add(scid)

    # Guard against any Grade D sibling collisions on (surviving_compound_id, polarity, adduct)
    sib_by_key = defaultdict(list)
    for fid, f in feat_records.items():
        if f["compound_id"] in touched_cids:
            sib_by_key[(f["compound_id"], f["polarity"], clean_str(f["adduct"]))].append(fid)
    for (scid, pol, add), fids in sib_by_key.items():
        if len(fids) < 2:
            continue
        grade_d_only = [x for x in fids if clean_str(feat_records[x]["quality_grade"]) == "D"]
        assert len(grade_d_only) >= len(fids) - 1, f"Unexpected non-Grade-D collision after sibling move on {(scid, pol, add)}: {fids}"
        surv = pick_survivor(fids)
        for rf_id in [x for x in fids if x != surv]:
            rf = feat_records[rf_id]
            ret_rt = float(rf["canonical_rt_dionex_min"])
            surv_rt = float(feat_records[surv]["canonical_rt_dionex_min"])
            sp_mask = spec_df["feature_id"] == rf_id
            n_moved = int(sp_mask.sum())
            if n_moved > 0:
                spec_df.loc[sp_mask, "feature_id"] = surv
                spec_df.loc[sp_mask, "precursor_mz"] = float(feat_records[surv]["canonical_mz"])
            for k in [k for k in list(fce_map.keys()) if k[0] == rf_id]:
                _, cname = k
                r_fce = fce_map.pop(k)
                s_key = (surv, cname)
                if s_key not in fce_map:
                    r_fce["feature_id"] = surv
                    fce_map[s_key] = r_fce
                else:
                    s_fce = fce_map[s_key]
                    fcs = [float(v) for v in (s_fce.get("blank_fc"), r_fce.get("blank_fc")) if pd.notna(v)]
                    s_fce["blank_fc"] = max(fcs) if fcs else np.nan
                    reps = [int(v) for v in (s_fce.get("n_replicates"), r_fce.get("n_replicates")) if pd.notna(v)]
                    s_fce["n_replicates"] = max(reps) if reps else 0
            del feat_records[rf_id]
            touched_fids.add(surv)
            manifest_rows.append({
                "retired_feature_id": rf_id,
                "retired_compound_id": scid,
                "surviving_feature_id": surv,
                "surviving_compound_id": scid,
                "structural_name": clean_str(comp_records[scid]["structural_name"]),
                "polarity": pol,
                "adduct": add,
                "retired_rt_min": round(ret_rt, 3),
                "surviving_rt_min": round(surv_rt, 3),
                "max_ms2_cos": np.nan,
                "merge_reason": "same_ik14_grade_d_sibling_collision",
                "n_moved_spectra": n_moved,
            })

    # Recompute spectral stats across surviving features & FCE ms2/grade for touched features
    recompute_feature_spectral_stats(feat_records, spec_df)
    _recompute_fce_ms2_for_features(touched_fids, feat_records, spec_df, fce_map)

    # Preserve monotonic homologue series when retiring a compound that held one
    for rcid, scid in sorted(retired_to_surv_cmp.items()):
        rc = comp_records[rcid]
        sc = comp_records[scid]
        rhom = clean_str(rc.get("homologue_series_id", ""))
        shom = clean_str(sc.get("homologue_series_id", ""))
        if rhom and not shom:
            # Check if assigning rhom to sc preserves strict RT monotonicity when sorted by rep_mz
            peers = [
                (float(c["rep_mz"]), float(c["canonical_rt_dionex_min"]))
                for cid_p, c in comp_records.items()
                if cid_p != rcid and cid_p not in retired_to_surv_cmp and clean_str(c.get("homologue_series_id", "")) == rhom
            ]
            peers.append((float(sc["rep_mz"]), float(sc["canonical_rt_dionex_min"])))
            peers.sort(key=lambda x: x[0])
            if len(peers) >= 3 and all(peers[k + 1][1] >= peers[k][1] for k in range(len(peers) - 1)):
                sc["homologue_series_id"] = rhom
                sc["homologue_step_name"] = clean_str(rc.get("homologue_step_name", ""))

    # Retire orphaned compounds cleanly
    feats_by_cid_post = defaultdict(list)
    for f in feat_records.values():
        feats_by_cid_post[f["compound_id"]].append(f)

    retired_cids_actual = sorted([cid for cid in list(comp_records.keys()) if cid not in feats_by_cid_post])
    for rcid in retired_cids_actual:
        del comp_records[rcid]

    # Recompute derived compound columns for all touched surviving compounds
    for scid in sorted(touched_cids):
        if scid not in comp_records:
            continue
        sc = comp_records[scid]
        flist = feats_by_cid_post[scid]
        sc["paper_ids"] = _join_ordered_unique([f.get("paper_id", "") for f in flist])
        sc["in_original_paper"] = 1 if any(bool(f.get("in_original_paper", 0)) for f in flist) else 0
        sc["paper_containers"] = _join_ordered_unique([f.get("paper_containers", "") for f in flist], CONTAINER_ORDER)
        sc["containers_list"] = _join_ordered_unique([f.get("containers_list", "") for f in flist], CONTAINER_ORDER)
        sc["n_containers"] = len([c for c in sc["containers_list"].split(";") if c])
        sc["is_cross_container"] = 1 if sc["n_containers"] >= 2 else 0
        sc["polarities"] = _join_ordered_unique([f.get("polarity", "") for f in flist])
        sc["n_ion_features"] = len(flist)
        sc["quality_grade"] = max((clean_str(f["quality_grade"]) for f in flist), key=lambda g: GRADE_RANK.get(g, 0))
        sc["library_role"] = max((clean_str(f["library_role"]) for f in flist), key=lambda r: ROLE_RANK.get(r, 0))
        sc["elution_profile"] = (
            "continuous_bleed"
            if any(clean_str(f.get("elution_profile", "")) == "continuous_bleed" for f in flist)
            else "chromatographic_peak"
        )
        sc["solvent_overlap_flag"] = 1 if any(bool(f.get("solvent_overlap_flag", 0)) for f in flist) else 0
        if scid in surv_cmp_notes:
            cnote = f"[RT-free same-ion merge: {'; '.join(sorted(surv_cmp_notes[scid]))}]"
            assert INTERNAL.search(cnote) is None, f"INTERNAL regex hit in compound note: {cnote}"
            base_crat = clean_str(sc.get("annotation_rationale", ""))
            sc["annotation_rationale"] = f"{base_crat} {cnote}".strip()

    # Export manifest CSV cleanly
    manifest_cols = [
        "retired_feature_id",
        "retired_compound_id",
        "surviving_feature_id",
        "surviving_compound_id",
        "structural_name",
        "polarity",
        "adduct",
        "retired_rt_min",
        "surviving_rt_min",
        "max_ms2_cos",
        "merge_reason",
        "n_moved_spectra",
    ]
    manifest_df = (
        pd.DataFrame(manifest_rows)[manifest_cols]
        .sort_values(["surviving_feature_id", "retired_rt_min", "retired_feature_id"])
        .reset_index(drop=True)
    )
    manifest_csv.parent.mkdir(parents=True, exist_ok=True)
    manifest_df.to_csv(manifest_csv, index=False)
    m_hit = INTERNAL.search(manifest_csv.read_text(encoding="utf-8"))
    assert m_hit is None, f"INTERNAL regex hit in RT-free ion merge manifest: {m_hit.group(0)}"

    return {
        "n_groups": len(planned_merges),
        "retired_features_count": len(manifest_df),
        "retired_compounds_count": len(retired_cids_actual),
        "moved_spectra_count": int(n_moved_spectra_total),
        "moved_siblings": moved_siblings,
        "retired_feature_ids": sorted(manifest_df["retired_feature_id"].astype(str).tolist()),
        "retired_compound_ids": retired_cids_actual,
        "surviving_feature_ids": sorted(manifest_df["surviving_feature_id"].astype(str).unique().tolist()),
        "surviving_compound_ids": sorted(manifest_df["surviving_compound_id"].astype(str).unique().tolist()),
        "touched_compound_ids": sorted(touched_cids),
        "excluded_groups": excluded_groups,
        "manifest_rows": manifest_df.to_dict("records"),
    }


def consolidate_dual_polarity_curated(
    comp_records,
    feat_records,
    manifest_csv=DUAL_POL_MERGE_MANIFEST_CSV,
):
    """Apply curated dual-polarity compound consolidations (preserving 100% of feature_ids).

    Re-parents Positive adduct features from legacy unannotated Level_5 compounds onto their
    chemically verified Negative compound_id, corrects adduct labels (<3 ppm verified),
    recomputes surviving compound metadata (polarities, containers_list, paper_ids, n_ion_features,
    quality_grade, library_role, rep_mz), retires orphaned legacy compounds, and emits a clean
    public manifest CSV with zero INTERNAL regex leaks.
    """
    manifest_rows = []
    retired_cids_all = []
    surviving_cids_all = []
    reparented_fids_all = []

    for spec in DUAL_POLARITY_MERGE_SPECS:
        scid = spec["surviving_compound_id"]
        rcids = list(spec["retired_compound_ids"])
        exp_formula = spec["expected_formula"]
        feat_adducts = spec["feature_adducts"]
        ann_src = spec["annotation_source"]
        rat_note = spec["rationale_note"]

        assert scid in comp_records, f"Surviving compound missing: {scid}"
        assert INTERNAL.search(ann_src) is None, f"INTERNAL regex hit in annotation_source: {ann_src}"
        assert INTERNAL.search(rat_note) is None, f"INTERNAL regex hit in rationale_note: {rat_note}"

        sc = comp_records[scid]
        assert clean_str(sc["formula"]) == exp_formula, f"{scid} formula mismatch: {sc['formula']} != {exp_formula}"
        assert clean_str(sc["schymanski_level"]) == "Level_2b", f"{scid} expected Level_2b, got {sc['schymanski_level']}"
        assert clean_str(sc["recommended_action"]) == "EXCLUDE_UNANNOTATED_LEACHABLE", (
            f"Policy A2 guard: expected EXCLUDE_UNANNOTATED_LEACHABLE on {scid}, got {sc['recommended_action']}"
        )
        assert clean_str(sc.get("smiles", "")) and clean_str(sc.get("inchikey", "")), f"Missing SMILES/InChIKey on {scid}"
        assert Chem.MolFromSmiles(clean_str(sc["smiles"])) is not None, f"Invalid RDKit SMILES on {scid}"

        # Verify retired compounds exist and hold exactly the specified feature_ids
        actual_rcid_fids = set()
        for rcid in rcids:
            assert rcid in comp_records, f"Retired compound missing: {rcid}"
            assert not clean_str(comp_records[rcid].get("homologue_series_id", "")), (
                f"Retired compound {rcid} unexpectedly belongs to a homologue series!"
            )
            rc_fids = [fid for fid, f in feat_records.items() if f["compound_id"] == rcid]
            assert rc_fids, f"Retired compound {rcid} has 0 features!"
            actual_rcid_fids.update(rc_fids)
        assert actual_rcid_fids == set(feat_adducts.keys()), (
            f"Feature set mismatch for {rcids} -> {scid}: actual={sorted(actual_rcid_fids)} != expected={sorted(feat_adducts.keys())}"
        )

        # Re-parent each Positive feature cleanly (preserving feature_id, spectra, FCE)
        for fid, new_adduct in sorted(feat_adducts.items()):
            f = feat_records[fid]
            old_cid = f["compound_id"]
            old_adduct = clean_str(f["adduct"])
            old_schy = clean_str(f["schymanski_level"])
            obs_mz = float(f["canonical_mz"])
            ppm_theo = verify_curated_adduct_ppm(exp_formula, new_adduct, obs_mz, max_ppm=3.0)

            f_rat = (
                f"Re-parented from {old_cid} to {scid} ({exp_formula} {new_adduct}, "
                f"{ppm_theo:+.2f} ppm vs theory). {rat_note}"
            )
            assert INTERNAL.search(f_rat) is None, f"INTERNAL regex hit in feature rationale: {f_rat}"

            f["compound_id"] = scid
            f["adduct"] = new_adduct
            f["charge"] = 1
            f["schymanski_level"] = sc["schymanski_level"]
            f["annotation_source"] = ann_src
            f["annotation_rationale"] = f_rat
            f["recommended_action"] = sc["recommended_action"]
            f["endogenous_analogue_status"] = sc["endogenous_analogue_status"]
            f["is_endogenous_lipid_mimic"] = int(bool(sc["is_endogenous_lipid_mimic"]))
            reparented_fids_all.append(fid)

            manifest_rows.append({
                "feature_id": fid,
                "retired_compound_id": old_cid,
                "surviving_compound_id": scid,
                "structural_name": clean_str(sc["structural_name"]),
                "formula": exp_formula,
                "polarity": clean_str(f["polarity"]),
                "canonical_mz": round(obs_mz, 5),
                "old_adduct": old_adduct,
                "new_adduct": new_adduct,
                "ppm_vs_theory": ppm_theo,
                "quality_grade": clean_str(f["quality_grade"]),
                "n_spectra_AHigh": int(f["n_spectra_AHigh"]),
                "old_schymanski_level": old_schy,
                "new_schymanski_level": clean_str(sc["schymanski_level"]),
                "paper_id": clean_str(f.get("paper_id", "")),
                "containers_list": clean_str(f.get("containers_list", "")),
                "merge_reason": spec["merge_reason"],
            })

        # Retire orphaned legacy compounds
        for rcid in rcids:
            rem = [fid for fid, f in feat_records.items() if f["compound_id"] == rcid]
            assert not rem, f"Retired compound {rcid} still referenced by features: {rem}"
            del comp_records[rcid]
            retired_cids_all.append(rcid)

        # Recompute surviving compound metadata across ALL its features (Neg + Pos)
        flist = [f for f in feat_records.values() if f["compound_id"] == scid]
        sc["paper_ids"] = _join_ordered_unique([f.get("paper_id", "") for f in flist])
        sc["in_original_paper"] = 1 if any(bool(f.get("in_original_paper", 0)) for f in flist) else 0
        sc["paper_containers"] = _join_ordered_unique([f.get("paper_containers", "") for f in flist], CONTAINER_ORDER)
        sc["containers_list"] = _join_ordered_unique([f.get("containers_list", "") for f in flist], CONTAINER_ORDER)
        sc["n_containers"] = len([c for c in sc["containers_list"].split(";") if c])
        sc["is_cross_container"] = 1 if sc["n_containers"] >= 2 else 0
        sc["polarities"] = _join_ordered_unique([f.get("polarity", "") for f in flist])
        sc["n_ion_features"] = len(flist)
        sc["quality_grade"] = max((clean_str(f["quality_grade"]) for f in flist), key=lambda g: GRADE_RANK.get(g, 0))
        sc["library_role"] = max((clean_str(f["library_role"]) for f in flist), key=lambda r: ROLE_RANK.get(r, 0))
        sc["elution_profile"] = (
            "continuous_bleed"
            if any(clean_str(f.get("elution_profile", "")) == "continuous_bleed" for f in flist)
            else "chromatographic_peak"
        )
        sc["solvent_overlap_flag"] = 1 if any(bool(f.get("solvent_overlap_flag", 0)) for f in flist) else 0
        sc["annotation_source"] = ann_src
        base_crat = clean_str(sc.get("annotation_rationale", ""))
        sc["annotation_rationale"] = f"{base_crat} {rat_note}".strip()
        assert INTERNAL.search(sc["annotation_rationale"]) is None

        # Verify rep_mz sits on a Grade A primary ion of the surviving compound
        rep_match = [f for f in flist if abs(float(f["canonical_mz"]) - float(sc["rep_mz"])) < 1e-4]
        assert rep_match and rep_match[0]["quality_grade"] == "A", (
            f"Surviving compound {scid} rep_mz={sc['rep_mz']} is not a Grade A feature!"
        )
        surviving_cids_all.append(scid)

    manifest_cols = [
        "feature_id", "retired_compound_id", "surviving_compound_id", "structural_name", "formula",
        "polarity", "canonical_mz", "old_adduct", "new_adduct", "ppm_vs_theory",
        "quality_grade", "n_spectra_AHigh", "old_schymanski_level", "new_schymanski_level",
        "paper_id", "containers_list", "merge_reason",
    ]
    manifest_df = (
        pd.DataFrame(manifest_rows)[manifest_cols]
        .sort_values(["surviving_compound_id", "retired_compound_id", "feature_id"])
        .reset_index(drop=True)
    )
    manifest_csv.parent.mkdir(parents=True, exist_ok=True)
    manifest_df.to_csv(manifest_csv, index=False)
    m_hit = INTERNAL.search(manifest_csv.read_text(encoding="utf-8"))
    assert m_hit is None, f"INTERNAL regex hit in dual-polarity merge manifest: {m_hit.group(0)}"

    return {
        "n_groups": len(DUAL_POLARITY_MERGE_SPECS),
        "retired_compounds_count": len(retired_cids_all),
        "reparented_features_count": len(reparented_fids_all),
        "retired_compound_ids": sorted(retired_cids_all),
        "surviving_compound_ids": sorted(surviving_cids_all),
        "reparented_feature_ids": sorted(reparented_fids_all),
        "manifest_rows": manifest_df.to_dict("records"),
    }


def write_standard_msp_and_mgf(spec_df, feat_map, comp_map, msp_path, mgf_path, polarity):
    n_written = 0
    with open(msp_path, "w", encoding="utf-8", newline="\n") as fmsp, open(mgf_path, "w", encoding="utf-8", newline="\n") as fmgf:
        for _, s in spec_df.iterrows():
            peaks = json.loads(s["peaks_json"])
            if not peaks:
                continue
            fid = s["feature_id"]
            f = feat_map[fid]
            cid = f["compound_id"]
            c = comp_map[cid]

            canon_mz = float(f["canonical_mz"])
            obs_mz = float(s["obs_prec_mz"])
            off_ppm = float(s["prec_offset_ppm"]) if pd.notna(s["prec_offset_ppm"]) else 0.0
            spec_rt_min = round(float(s["dionex_rt_min"]), 3)
            spec_rt_sec = round(spec_rt_min * 60.0, 2)
            canon_rt_min = float(f["canonical_rt_dionex_min"])
            obs_rt_min = float(s["obs_rt_min"]) if pd.notna(s["obs_rt_min"]) else spec_rt_min
            charge = int(f["charge"]) if pd.notna(f["charge"]) and int(f["charge"]) > 0 else 1
            adduct = clean_str(f["adduct"]) or ("[M+H]+" if polarity == "Positive" else "[M-H]-")
            sname = clean_str(c["structural_name"])
            title_core = f"{s['spectrum_id']} | {fid}" + (f" | {sname}" if sname else "")
            title_core = re.sub(r"[\r\n]+", " ", title_core).strip()

            formula = clean_str(c["formula"])
            smiles = clean_str(c["smiles"])
            inchikey = clean_str(c["inchikey"])
            paper_id = clean_str(f["paper_id"])
            action = clean_str(s["recommended_action"])
            endo_status = clean_str(f["endogenous_analogue_status"])
            role = clean_str(f["library_role"])
            qgrade = clean_str(f["quality_grade"])
            squal = clean_str(s["spec_quality"])
            in_pap = "True" if bool(f["in_original_paper"]) else "False"
            containers = clean_str(f["containers_list"])
            is_xc = "True" if bool(f["is_cross_container"]) else "False"
            mimic = "True" if bool(f["is_endogenous_lipid_mimic"]) else "False"
            solv_ov = "True" if bool(f.get("solvent_overlap_flag", False)) else "False"
            tier = clean_str(s["quality_tier"])
            inst = clean_str(s["instrument"])
            inst_type = clean_str(s["analyzer_type"])
            ce = clean_str(s["collision_energy"])
            acq = clean_str(s["acq_mode"])
            hom_id = clean_str(c["homologue_series_id"])
            keller_hint = clean_str(c.get("keller2008_putative_note", "")).replace(";", ",")
            schy = clean_str(f.get("schymanski_level", "")) or clean_str(c.get("schymanski_level", "")) or "Level_5"
            ann_src = clean_str(f.get("annotation_source", "")) or clean_str(c.get("annotation_source", ""))
            canopus = clean_str(f.get("sirius_canopus_class", "")) or clean_str(c.get("sirius_canopus_class", ""))
            elut = clean_str(f.get("elution_profile", "")) or "chromatographic_peak"

            meta_kv = [
                ("LCAT_SPEC", s["spectrum_id"]),
                ("LCAT_FEAT", fid),
                ("LCAT_CMP", cid),
                ("VERSION", VERSION),
                ("LIBRARY_ROLE", role),
                ("QUALITY_GRADE", qgrade),
                ("SPEC_QUALITY", squal),
                ("QUALITY", tier),
                ("SCHYMANSKI_LEVEL", schy),
                ("ELUTION_PROFILE", elut),
                ("IN_ORIGINAL_PAPER", in_pap),
                ("CONTAINERS", containers),
                ("IS_CROSS_CONTAINER", is_xc),
                ("ENDOGENOUS_STATUS", endo_status),
                ("ACTION", action),
                ("ENDOGENOUS_MIMIC", mimic),
                ("SOLVENT_OVERLAP", solv_ov),
                ("ACQ_MODE", acq),
                ("CONFIDENCE", clean_str(f["confidence_tier"])),
                ("N_PLATFORMS", str(int(f["n_platforms_detected"]))),
                ("OBS_PRECURSORMZ", f"{obs_mz:.5f}"),
                ("PREC_OFFSET_PPM", f"{off_ppm:+.2f}"),
                ("CANONICAL_RT", f"{canon_rt_min:.3f}"),
                ("OBS_RT", f"{obs_rt_min:.3f}"),
            ]
            if ann_src:
                meta_kv.append(("ANNOTATION_SOURCE", ann_src))
            if canopus:
                meta_kv.append(("SIRIUS_CANOPUS_CLASS", canopus))
            if paper_id:
                meta_kv.append(("PAPER_ID", paper_id))
            if pd.notna(s["precursor_purity"]):
                meta_kv.append(("PURITY", f"{float(s['precursor_purity']):.3f}"))
            if pd.notna(s["ms2_snr"]):
                meta_kv.append(("SNR", f"{float(s['ms2_snr']):.1f}"))
            if pd.notna(s["cross_plat_ms2_max_cos"]):
                meta_kv.append(("XPLAT_COS", f"{float(s['cross_plat_ms2_max_cos']):.3f}"))
            if pd.notna(f["rt_bruker_min"]):
                meta_kv.append(("RT_BRUKER", f"{float(f['rt_bruker_min']):.3f}"))
            if pd.notna(f["rt_qehf_min"]):
                meta_kv.append(("RT_QEHF", f"{float(f['rt_qehf_min']):.3f}"))
            if pd.notna(f["rt_agilent_min"]):
                meta_kv.append(("RT_AGILENT", f"{float(f['rt_agilent_min']):.3f}"))
            if pd.notna(f["rt_exploris_min"]):
                meta_kv.append(("RT_EXPLORIS", f"{float(f['rt_exploris_min']):.3f}"))
            if bool(s.get("rt_extrapolated_gt25m", False)):
                meta_kv.append(("RT_EXTRAPOLATED_GT25M", "True"))
            if hom_id:
                meta_kv.append(("HOMOLOGUE", hom_id))
            if bool(s.get("ms2_conflict_flag", False)):
                meta_kv.append(("MS2_CONFLICT", "True"))
            if keller_hint:
                meta_kv.append(("KELLER2008_MS1_HINT", keller_hint))

            meta_kv = [(k, re.sub(r"[\r\n]+", " ", str(v)).replace(";", ",").replace("=", ":")) for k, v in meta_kv]
            comment_str = ";".join(f"{k}={v}" for k, v in meta_kv)

            fmsp.write(f"NAME: {title_core}\n")
            fmsp.write(f"PRECURSORMZ: {canon_mz:.5f}\n")
            fmsp.write(f"PRECURSORTYPE: {adduct}\n")
            fmsp.write(f"RETENTIONTIME: {spec_rt_min:.3f}\n")
            fmsp.write(f"IONMODE: {polarity}\n")
            fmsp.write(f"INSTRUMENTTYPE: {inst_type}\n")
            fmsp.write(f"INSTRUMENT: {inst}\n")
            fmsp.write(f"COLLISIONENERGY: {ce}\n")
            if formula:
                fmsp.write(f"FORMULA: {formula}\n")
            if smiles:
                fmsp.write(f"SMILES: {smiles}\n")
            if inchikey:
                fmsp.write(f"INCHIKEY: {inchikey}\n")
            fmsp.write(f"COMMENT: {comment_str}\n")
            fmsp.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                fmsp.write(f"{m:.5f} {i:.3f}\n")
            fmsp.write("\n")

            ch_sign = "+" if polarity == "Positive" else "-"
            fmgf.write("BEGIN IONS\n")
            fmgf.write(f"TITLE={title_core}\n")
            fmgf.write(f"PEPMASS={canon_mz:.5f}\n")
            fmgf.write(f"CHARGE={charge}{ch_sign}\n")
            fmgf.write(f"RTINSECONDS={spec_rt_sec:.2f}\n")
            fmgf.write(f"IONMODE={polarity}\n")
            fmgf.write(f"ADDUCT={adduct}\n")
            fmgf.write(f"SPECTRUMID={s['spectrum_id']}\n")
            fmgf.write(f"FEATURE_ID={fid}\n")
            fmgf.write(f"COMPOUND_ID={cid}\n")
            fmgf.write(f"INSTRUMENTTYPE={inst_type}\n")
            fmgf.write(f"INSTRUMENT={inst}\n")
            fmgf.write(f"COLLISION_ENERGY={ce}\n")
            for k, v in meta_kv:
                if k in ("LCAT_SPEC", "LCAT_FEAT", "LCAT_CMP"):
                    continue
                fmgf.write(f"{k}={v}\n")
            if formula:
                fmgf.write(f"FORMULA={formula}\n")
            if smiles:
                fmgf.write(f"SMILES={smiles}\n")
            if inchikey:
                fmgf.write(f"INCHIKEY={inchikey}\n")
            for m, i in peaks:
                fmgf.write(f"{m:.5f} {i:.3f}\n")
            fmgf.write("END IONS\n\n")
            n_written += 1
    return n_written


def write_level1_standards_msp_and_mgf(l1_df, msp_path, mgf_path):
    n_written = 0
    with open(msp_path, "w", encoding="utf-8", newline="\n") as fmsp, open(mgf_path, "w", encoding="utf-8", newline="\n") as fmgf:
        for _, r in l1_df.iterrows():
            peaks = json.loads(r["peaks_json"])
            if not peaks:
                continue
            sid = clean_str(r["std_spectrum_id"])
            cname = clean_str(r["chemical_name"])
            cclass = clean_str(r["chemical_class"])
            series_id = clean_str(r["series_id"])
            formula = clean_str(r["formula"])
            smiles = clean_str(r["smiles"])
            inchikey = clean_str(r["inchikey"])
            adduct = clean_str(r["adduct"]) or "[M+H]+"
            pol = "Positive" if clean_str(r["polarity"]) in ("Pos", "Positive") else "Negative"
            ch_sign = "+" if pol == "Positive" else "-"
            charge = int(r["charge"]) if pd.notna(r["charge"]) and int(r["charge"]) > 0 else 1
            theo_mz = float(r["theo_prec_mz"])
            obs_mz = float(r["obs_prec_mz"])
            off_ppm = float(r["prec_offset_ppm"]) if pd.notna(r["prec_offset_ppm"]) else 0.0
            rt_min = round(float(r["dionex_rt_min"]), 3)
            rt_sec = round(rt_min * 60.0, 2)
            obs_rt = round(float(r["obs_rt_min"]), 3) if pd.notna(r["obs_rt_min"]) else rt_min
            inst = clean_str(r["platform"])
            inst_type = clean_str(r["analyzer_type"])
            ce = clean_str(r["collision_energy"])
            acq = clean_str(r["acq_mode"])
            qtier = clean_str(r["quality_tier"])
            iso_tag = clean_str(r["isotope_tag"]) or "M0"
            title_core = re.sub(r"[\r\n]+", " ", f"{sid} | {cname} | {adduct} | {ce}").strip()

            meta_kv = [
                ("LCAT_STD_SPEC", sid),
                ("VERSION", VERSION),
                ("LIBRARY_ROLE", "LEVEL1_AUTHENTIC_STANDARDS_SUPPLEMENTARY"),
                ("SCHYMANSKI_LEVEL", "Level_1"),
                ("SERIES_ID", series_id),
                ("CHEMICAL_CLASS", cclass),
                ("ISOTOPE_TAG", iso_tag),
                ("QUALITY", qtier),
                ("ACTION", "EXCLUDE_CONFIRMED_EXOGENOUS"),
                ("ENDOGENOUS_STATUS", "CONFIRMED_EXOGENOUS"),
                ("ACQ_MODE", acq),
                ("OBS_PRECURSORMZ", f"{obs_mz:.5f}"),
                ("PREC_OFFSET_PPM", f"{off_ppm:+.2f}"),
                ("OBS_RT", f"{obs_rt:.3f}"),
                ("RT_CAL_SOURCE", clean_str(r["rt_cal_source"])),
                ("SOURCE_FILE", clean_str(r["source_file"])),
            ]
            if pd.notna(r["precursor_purity"]):
                meta_kv.append(("PURITY", f"{float(r['precursor_purity']):.3f}"))
            if pd.notna(r["ms2_snr"]):
                meta_kv.append(("SNR", f"{float(r['ms2_snr']):.1f}"))
            amb = clean_str(r.get("structure_ambiguity_note", ""))
            if amb:
                meta_kv.append(("STRUCTURE_NOTE", amb))

            meta_kv = [(k, re.sub(r"[\r\n]+", " ", str(v)).replace(";", ",").replace("=", ":")) for k, v in meta_kv]
            comment_str = ";".join(f"{k}={v}" for k, v in meta_kv)

            fmsp.write(f"NAME: {title_core}\n")
            fmsp.write(f"PRECURSORMZ: {theo_mz:.5f}\n")
            fmsp.write(f"PRECURSORTYPE: {adduct}\n")
            fmsp.write(f"RETENTIONTIME: {rt_min:.3f}\n")
            fmsp.write(f"IONMODE: {pol}\n")
            fmsp.write(f"INSTRUMENTTYPE: {inst_type}\n")
            fmsp.write(f"INSTRUMENT: {inst}\n")
            fmsp.write(f"COLLISIONENERGY: {ce}\n")
            if formula:
                fmsp.write(f"FORMULA: {formula}\n")
            if smiles:
                fmsp.write(f"SMILES: {smiles}\n")
            if inchikey:
                fmsp.write(f"INCHIKEY: {inchikey}\n")
            fmsp.write(f"COMMENT: {comment_str}\n")
            fmsp.write(f"Num Peaks: {len(peaks)}\n")
            for m, i in peaks:
                fmsp.write(f"{m:.5f} {i:.3f}\n")
            fmsp.write("\n")

            fmgf.write("BEGIN IONS\n")
            fmgf.write(f"TITLE={title_core}\n")
            fmgf.write(f"PEPMASS={theo_mz:.5f}\n")
            fmgf.write(f"CHARGE={charge}{ch_sign}\n")
            fmgf.write(f"RTINSECONDS={rt_sec:.2f}\n")
            fmgf.write(f"IONMODE={pol}\n")
            fmgf.write(f"ADDUCT={adduct}\n")
            fmgf.write(f"SPECTRUMID={sid}\n")
            fmgf.write(f"INSTRUMENTTYPE={inst_type}\n")
            fmgf.write(f"INSTRUMENT={inst}\n")
            fmgf.write(f"COLLISION_ENERGY={ce}\n")
            for k, v in meta_kv:
                if k == "LCAT_STD_SPEC":
                    continue
                fmgf.write(f"{k}={v}\n")
            if formula:
                fmgf.write(f"FORMULA={formula}\n")
            if smiles:
                fmgf.write(f"SMILES={smiles}\n")
            if inchikey:
                fmgf.write(f"INCHIKEY={inchikey}\n")
            for m, i in peaks:
                fmgf.write(f"{m:.5f} {i:.3f}\n")
            fmgf.write("END IONS\n\n")
            n_written += 1
    return n_written


def main():
    parser = argparse.ArgumentParser(description="Build Lipid CAT Reference Database v0.3.2")
    parser.add_argument("--keep-v031-files", action="store_true", help="Do not delete obsolete v0.3.1 files in ref_db/")
    args = parser.parse_args()

    t0 = time.time()
    print(f"=== Building LipidCAT Multi-Container Reference Database {VERSION} ===", flush=True)

    # ------------------------------------------------------------------
    # STAGE 0: Load Frozen Sanitized v0.3.1 Baseline Snapshot
    # ------------------------------------------------------------------
    snap_sql, snap_qmsp = ensure_v031_frozen_snapshot()
    comp_df, feat_df, spec_df, quar_df, fce_df, l1_std_df = load_baseline_sqlite(snap_sql)
    qmsp_v031_txt = snap_qmsp.read_text(encoding="utf-8")

    v031_feat_ids = set(feat_df["feature_id"])
    v031_exog_cmp_ids = set(comp_df.loc[comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "compound_id"])
    v013_e_cmp_ids = {c for c in comp_df["compound_id"] if str(c).startswith("LCAT_E_CMP_")}
    v013_e_feat_ids = {f for f in feat_df["feature_id"] if str(f).startswith("LCAT_E_")}
    v031_paper_feat_ids = set(feat_df.loc[feat_df["in_original_paper"].astype(bool), "feature_id"])
    v031_corning_feat_ids = set(feat_df.loc[feat_df["containers_list"].str.contains("Corning", na=False), "feature_id"])
    print(
        f"Loaded frozen v0.3.1 baseline: compounds={len(comp_df)}, features={len(feat_df)}, "
        f"spectra={len(spec_df)}, quar={len(quar_df)}, fce={len(fce_df)}, l1_std={len(l1_std_df)}",
        flush=True,
    )

    comp_records = {r["compound_id"]: dict(r) for _, r in comp_df.iterrows()}
    feat_records = {r["feature_id"]: dict(r) for _, r in feat_df.iterrows()}
    fce_map = {(r["feature_id"], r["container"]): dict(r) for _, r in fce_df.iterrows()}
    spec_df = spec_df.copy()

    # Backfill measured same-day Eppendorf blank_fc when missing in frozen v0.3.1 snapshot (commit 794addb parity)
    epp_fc_idx = _load_epp_blank_fc_lookup()
    if epp_fc_idx is not None:
        n_epp_backfilled = 0
        for (fid, cname), fce in fce_map.items():
            if cname == "Eppendorf" and pd.isna(fce.get("blank_fc")) and fid in feat_records:
                fc_val = _lookup_epp_fc(epp_fc_idx, feat_records[fid])
                if pd.notna(fc_val):
                    fce["blank_fc"] = fc_val
                    n_epp_backfilled += 1
        if n_epp_backfilled:
            print(f"Stage 0 Backfilled measured same-day Eppendorf blank_fc on {n_epp_backfilled} FCE rows", flush=True)

    # Keep pre-stage baseline grade snapshot for untouched-feature idempotency check
    pre_grades = {fid: (f["quality_grade"], f["library_role"], int(f["n_spectra_core_AHigh"])) for fid, f in feat_records.items()}

    # ------------------------------------------------------------------
    # STAGE 1: Retire Exact 23 Verified Monotonic Post-Peak Tail Features
    # ------------------------------------------------------------------
    assert len(RETIRED_TAIL_SPECS) == 23, f"Expected 23 tail retirements, got {len(RETIRED_TAIL_SPECS)}"
    retired_fids = {r["retired_feature_id"] for r in RETIRED_TAIL_SPECS}
    retired_cids = {r["retired_compound_id"] for r in RETIRED_TAIL_SPECS}
    assert len(retired_fids) == 23 and len(retired_cids) == 23
    assert "LCAT_MC_POS_0099" not in retired_fids, "Protected Butylparaben isomer LCAT_MC_POS_0099 must NOT be retired!"

    # Map compound -> feature IDs before retirement
    feats_by_cid_pre = defaultdict(list)
    for fid, f in feat_records.items():
        feats_by_cid_pre[f["compound_id"]].append(fid)

    manifest_rows = []
    n_retired_spectra_total = 0
    n_retired_fce_total = 0
    for rec in RETIRED_TAIL_SPECS:
        fid = rec["retired_feature_id"]
        cid = rec["retired_compound_id"]
        pfid = rec["parent_feature_id"]
        pcid = rec["parent_compound_id"]

        assert fid in feat_records, f"Missing retired feature {fid}"
        assert cid in comp_records, f"Missing retired compound {cid}"
        assert pfid in feat_records and pfid not in retired_fids, f"Invalid parent feature {pfid}"
        assert pcid in comp_records and pcid not in retired_cids, f"Invalid parent compound {pcid}"

        f = feat_records[fid]
        c = comp_records[cid]
        assert fid.startswith("LCAT_MC_"), f"Refusing to retire non-LCAT_MC feature: {fid}"
        assert not bool(f["in_original_paper"]), f"Refusing to retire paper feature: {fid}"
        assert "Corning" not in clean_str(f["containers_list"]), f"Refusing to retire Corning feature: {fid}"
        assert f["recommended_action"] != "WARN_QUANT_INTERFERENCE", f"Refusing to retire WARN feature: {fid}"
        assert f["compound_id"] == cid, f"Compound mismatch on {fid}: {f['compound_id']} != {cid}"
        assert len(feats_by_cid_pre[cid]) == 1, f"Non-singleton compound on tail retirement {cid}: {feats_by_cid_pre[cid]}"
        assert not clean_str(c.get("homologue_series_id", "")), f"Tail {cid} belongs to homologue series!"
        assert abs(float(f["canonical_mz"]) - rec["canonical_mz"]) < 1e-4
        assert abs(float(f["canonical_rt_dionex_min"]) - rec["tail_rt_min"]) < 1e-3

        sp_mask = spec_df["feature_id"] == fid
        n_sp = int(sp_mask.sum())
        assert n_sp == rec["n_retired_spectra"], f"Spectra count mismatch on {fid}: {n_sp} != {rec['n_retired_spectra']}"
        n_retired_spectra_total += n_sp

        # Remove feature, compound, and evidence rows
        del feat_records[fid]
        del comp_records[cid]
        fce_keys_to_del = [k for k in list(fce_map.keys()) if k[0] == fid]
        for k in fce_keys_to_del:
            del fce_map[k]
        n_retired_fce_total += len(fce_keys_to_del)

        manifest_rows.append({
            "retired_feature_id": fid,
            "retired_compound_id": cid,
            "parent_feature_id": pfid,
            "parent_compound_id": pcid,
            "parent_name": clean_str(comp_records[pcid]["structural_name"]),
            "polarity": rec["polarity"],
            "canonical_mz": rec["canonical_mz"],
            "delta_ppm": rec["delta_ppm"],
            "tail_rt_min": rec["tail_rt_min"],
            "parent_rt_min": rec["parent_rt_min"],
            "delta_rt_min": rec["delta_rt_min"],
            "max_cos50": rec["max_cos50"],
            "bp_ratio": rec["bp_ratio"],
            "ms1_height_ratio": rec["ms1_height_ratio"],
            "containers": rec["containers"],
            "n_retired_spectra": n_sp,
        })

    spec_df = spec_df[~spec_df["feature_id"].isin(retired_fids)].reset_index(drop=True)
    assert n_retired_spectra_total == 33, f"Expected 33 retired spectra, got {n_retired_spectra_total}"
    assert n_retired_fce_total == 23, f"Expected 23 retired FCE rows, got {n_retired_fce_total}"

    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    manifest_cols = [
        "retired_feature_id", "retired_compound_id", "parent_feature_id", "parent_compound_id",
        "parent_name", "polarity", "canonical_mz", "delta_ppm", "tail_rt_min", "parent_rt_min",
        "delta_rt_min", "max_cos50", "bp_ratio", "ms1_height_ratio", "containers", "n_retired_spectra",
    ]
    manifest_df = pd.DataFrame(manifest_rows)[manifest_cols]
    manifest_df.to_csv(TAIL_MANIFEST_CSV, index=False)
    # Verify manifest has zero INTERNAL regex hits
    m_hit = INTERNAL.search(TAIL_MANIFEST_CSV.read_text(encoding="utf-8"))
    assert m_hit is None, f"INTERNAL regex hit in tail manifest: {m_hit.group(0)}"
    print(
        f"Stage 1 Retired 23 monotonic post-peak tails ({n_retired_spectra_total} spectra, "
        f"23 singleton compounds, {n_retired_fce_total} FCE rows) -> {TAIL_MANIFEST_CSV.name}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # STAGE 2: In-DB High-Cosine MS/MS Annotation Propagation (23 -> Level_2b)
    # ------------------------------------------------------------------
    assert len(PROPAGATION_SPECS) == 23
    feats_by_cid_now = defaultdict(list)
    for fid, f in feat_records.items():
        feats_by_cid_now[f["compound_id"]].append(fid)

    spec_ces_by_fid = defaultdict(list)
    for _, s in spec_df.iterrows():
        spec_ces_by_fid[s["feature_id"]].append(clean_str(s["collision_energy"]))

    propagated_fids = []
    propagated_sibling_fids = []
    propagated_cids = set()
    prop_log = []

    for ps in PROPAGATION_SPECS:
        fid = ps["feature_id"]
        cid = ps["compound_id"]
        pfid = ps["parent_feature_id"]
        assert fid in feat_records and fid not in retired_fids, f"Propagation target missing/retired: {fid}"
        assert pfid in feat_records, f"Propagation parent missing: {pfid}"
        assert feat_records[fid]["compound_id"] == cid
        assert feat_records[fid]["schymanski_level"] == "Level_5", f"Expected Level_5 on {fid}, got {feat_records[fid]['schymanski_level']}"
        assert abs(ps["ppm_diff"]) <= 3.0 and ps["cos_gate"] >= 0.90

        # Verify >= 1 high-CE spectrum exists on target
        ces = spec_ces_by_fid.get(fid, [])
        assert any(any(tok in ce for tok in HIGH_CE_SUBSTRINGS) for ce in ces), f"No high-CE spectrum on {fid}: {ces}"

        # Verify chemical_class & short_name work cleanly with web_labels
        cat_code = category_of(ps["chemical_class"])
        sname_short = short_name(ps["structural_name"])
        assert cat_code and sname_short, f"Invalid web_labels output for {fid}: cat={cat_code}, short={sname_short}"

        # Verify Policy A2 safety
        action = ps["recommended_action"]
        if ps["is_mimic"]:
            assert action == "WARN_QUANT_INTERFERENCE"
        else:
            assert action == "EXCLUDE_UNANNOTATED_LEACHABLE", f"Policy A2 violation on {fid}: {action}"

        # Verify compound ion list cleanly
        sibling_adducts = ps.get("sibling_adducts", {})
        expected_ion_fids = {fid} | set(sibling_adducts.keys())
        actual_ion_fids = set(feats_by_cid_now[cid])
        assert actual_ion_fids == expected_ion_fids, f"Unexpected ion set on {cid}: {actual_ion_fids} != {expected_ion_fids}"

        # Verify theoretical adduct m/z error < 10 ppm on target
        f = feat_records[fid]
        ppm_theo = verify_curated_adduct_ppm(ps["formula"], ps["adduct"], float(f["canonical_mz"]), max_ppm=10.0)

        safety_clause = (
            "endogenous lipid mimic protected as WARN_QUANT_INTERFERENCE"
            if ps["is_mimic"]
            else "retained as EXCLUDE_UNANNOTATED_LEACHABLE per Policy A2"
        )
        rationale = (
            f"In-DB high-cosine MS/MS propagation from {pfid} ({ps['parent_label']}, "
            f"cos={ps['cos_gate']:.3f}, dppm={ps['ppm_diff']:.2f}, {ps['n_matched']} matched peaks); "
            f"{ps['formula']} {ps['adduct']} ({ppm_theo:+.2f} ppm vs theory); {safety_clause}."
        )
        assert INTERNAL.search(rationale) is None, f"INTERNAL regex hit in rationale for {fid}: {rationale}"

        # Update compound (strict Policy A2: empty smiles & inchikey on Level_2b)
        c = comp_records[cid]
        c["formula"] = ps["formula"]
        c["smiles"] = ""
        c["inchikey"] = ""
        c["structural_name"] = ps["structural_name"]
        c["chemical_class"] = ps["chemical_class"]
        c["schymanski_level"] = "Level_2b"
        c["annotation_source"] = "InternalMS2Propagation"
        c["annotation_level"] = "v0.3.2_Level_2b_InternalMS2Propagation"
        c["annotation_rationale"] = rationale
        c["is_endogenous_lipid_mimic"] = 1 if ps["is_mimic"] else 0
        c["recommended_action"] = action
        c["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[action]

        # Update primary target feature
        f["adduct"] = ps["adduct"]
        f["charge"] = 1
        f["schymanski_level"] = "Level_2b"
        f["annotation_source"] = "InternalMS2Propagation"
        f["annotation_rationale"] = rationale
        f["is_endogenous_lipid_mimic"] = 1 if ps["is_mimic"] else 0
        f["recommended_action"] = action
        f["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[action]
        propagated_fids.append(fid)
        propagated_cids.add(cid)

        # Update any co-eluting compound sibling (specifically LCAT_MC_POS_1512 [M-H2O+H]+ in LCAT_MC_CMP_1439)
        for sib_fid, sib_adduct in sibling_adducts.items():
            sf = feat_records[sib_fid]
            sib_ppm = verify_curated_adduct_ppm(ps["formula"], sib_adduct, float(sf["canonical_mz"]), max_ppm=10.0)
            sib_rationale = (
                f"Co-eluting {sib_adduct} ion ({sib_ppm:+.2f} ppm vs {ps['formula']}) grouped in {cid} "
                f"with MS/MS-propagated {fid} (from {pfid}, {ps['parent_label']}, cos={ps['cos_gate']:.3f}); "
                f"{safety_clause}."
            )
            assert INTERNAL.search(sib_rationale) is None
            sf["adduct"] = sib_adduct
            sf["charge"] = 1
            sf["schymanski_level"] = "Level_2b"
            sf["annotation_source"] = "InternalMS2Propagation"
            sf["annotation_rationale"] = sib_rationale
            sf["is_endogenous_lipid_mimic"] = 1 if ps["is_mimic"] else 0
            sf["recommended_action"] = action
            sf["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[action]
            propagated_sibling_fids.append(sib_fid)

        prop_log.append({
            "tier": ps["tier"], "feature_id": fid, "compound_id": cid, "parent_feature_id": pfid,
            "formula": ps["formula"], "adduct": ps["adduct"], "ppm_vs_theory": ppm_theo,
            "short_name": sname_short, "category": cat_code, "recommended_action": action,
            "siblings": sorted(sibling_adducts.keys()),
        })

    n_prop_warn_cmp = sum(1 for p in prop_log if p["recommended_action"] == "WARN_QUANT_INTERFERENCE")
    n_prop_exog_cmp = sum(1 for p in prop_log if p["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE")
    print(
        f"Stage 2 Propagated 23 direct Level_5 targets -> Level_2b ({len(propagated_cids)} compounds: "
        f"{n_prop_warn_cmp} WARN_QUANT_INTERFERENCE + {n_prop_exog_cmp} EXCLUDE_UNANNOTATED_LEACHABLE; "
        f"+{len(propagated_sibling_fids)} co-eluting compound sibling {propagated_sibling_fids})",
        flush=True,
    )

    # ------------------------------------------------------------------
    # STAGE 3: Clear Tier A (71) + Tier B (2) False Low-CE vs High-CE Conflicts
    # ------------------------------------------------------------------
    assert len(TIER_A_CLEAR_SPECS) == 71 and len(TIER_B_CLEAR_SPECS) == 2
    all_clear_map = {}
    for fid, sids in {**TIER_A_CLEAR_SPECS, **TIER_B_CLEAR_SPECS}.items():
        assert fid in feat_records and fid not in retired_fids, f"Conflict-clear feature missing/retired: {fid}"
        all_clear_map[fid] = sids

    spec_id_to_idx = {sid: idx for idx, sid in enumerate(spec_df["spectrum_id"])}
    cleared_sids = []
    n_cleared_xcos_lt03 = 0
    for fid, sids in sorted(all_clear_map.items()):
        for sid in sids:
            assert sid in spec_id_to_idx, f"Missing spectrum_id to clear: {sid}"
            idx = spec_id_to_idx[sid]
            assert spec_df.at[idx, "feature_id"] == fid, f"Spectrum {sid} belongs to {spec_df.at[idx, 'feature_id']}, not {fid}"
            assert bool(spec_df.at[idx, "ms2_conflict_flag"]), f"Spectrum {sid} was not flagged conflicted!"
            spec_df.at[idx, "ms2_conflict_flag"] = 0
            # Clear stale cross-CE/low-CE cross_plat_ms2_max_cos < 0.30 to NaN so unflagged Core_AHigh
            # spectra preserve the strict n_unflagged_lt03_core == 0 invariant (matching build_v0_2_0.py).
            xcos_val = spec_df.at[idx, "cross_plat_ms2_max_cos"]
            if pd.notna(xcos_val) and float(xcos_val) < 0.30:
                spec_df.at[idx, "cross_plat_ms2_max_cos"] = np.nan
                n_cleared_xcos_lt03 += 1
            cleared_sids.append(sid)

    assert len(cleared_sids) == 80, f"Expected 80 cleared spectra (77 Tier A + 3 Tier B), got {len(cleared_sids)}"
    n_unflagged_lt03_core = int(
        (
            (spec_df["quality_tier"] == "A_High")
            & (~spec_df["ms2_conflict_flag"].astype(bool))
            & spec_df["cross_plat_ms2_max_cos"].notna()
            & (spec_df["cross_plat_ms2_max_cos"] < 0.30)
        ).sum()
    )
    assert n_unflagged_lt03_core == 0, f"Core_AHigh spectra with cross_plat_ms2_max_cos < 0.30: {n_unflagged_lt03_core}"

    # Recompute spectral stats across all surviving features (same deterministic rules as build_v0_3_1.py)
    recompute_feature_spectral_stats(feat_records, spec_df)

    # Verify untouched features had zero unexpected grade/role/core drift
    touched_spectral_fids = set(all_clear_map.keys())
    drift_untouched = [
        fid for fid, f in feat_records.items()
        if fid not in touched_spectral_fids
        and (f["quality_grade"], f["library_role"], int(f["n_spectra_core_AHigh"])) != pre_grades[fid]
    ]
    assert not drift_untouched, f"Unexpected spectral grade drift on untouched features: {drift_untouched[:10]}"

    # Recompute feature_container_evidence (has_ms2, best_ms2_grade_in_container) across ALL surviving
    # features so 100% of FCE rows (13,512/13,512) agree exactly with spectra (including the 73 cleared
    # Tier A+B features and 12 stale inherited v0.3.0 demotion rows).
    specs_by_fid_df = {fid: grp for fid, grp in spec_df.groupby("feature_id")}
    fce_grade_upgrades = []
    fce_stale_hygiene_synced = []
    for fid in sorted(feat_records.keys()):
        grp = specs_by_fid_df.get(fid)
        for cname in [c.strip() for c in clean_str(feat_records[fid]["containers_list"]).split(";") if c.strip()]:
            fce = fce_map[(fid, cname)]
            old_has = int(fce["has_ms2"])
            old_g = str(fce["best_ms2_grade_in_container"])
            if grp is not None:
                c_grp = grp[grp["containers_list"].astype(str).str.contains(cname, na=False)]
                c_core = c_grp[(c_grp["quality_tier"] == "A_High") & (~c_grp["ms2_conflict_flag"].astype(bool))]
                c_ext = c_grp[c_grp["quality_tier"].isin(EXTENDED_TIERS)]
                new_has = 1 if len(c_ext) > 0 else 0
                if len(c_core) > 0 and c_core["instrument"].nunique() >= 2:
                    new_g = "A"
                elif len(c_core) > 0:
                    new_g = "B"
                elif len(c_ext) > 0:
                    new_g = "C"
                else:
                    new_g = "D"
            else:
                new_has = 0
                new_g = "D"
            fce["has_ms2"] = new_has
            fce["best_ms2_grade_in_container"] = new_g
            if new_has != old_has or new_g != old_g:
                rec_chg = (fid, cname, old_g, new_g)
                if fid in touched_spectral_fids:
                    fce_grade_upgrades.append(rec_chg)
                else:
                    fce_stale_hygiene_synced.append((fid, cname, old_has, old_g, new_has, new_g))

    # Verify Tier B restorations explicitly
    assert feat_records["LCAT_MC_POS_0180"]["quality_grade"] == "A"
    assert feat_records["LCAT_MC_POS_0180"]["library_role"] == "PRIMARY_MS2_CORE"
    assert feat_records["LCAT_MC_POS_0180"]["ms2_conflict_flag"] == 0
    assert feat_records["LCAT_MC_POS_0180"]["n_spectra_core_AHigh"] == 2
    assert feat_records["LCAT_MC_POS_0122"]["quality_grade"] == "A"
    assert feat_records["LCAT_MC_POS_0122"]["library_role"] == "PRIMARY_MS2_CORE"
    assert feat_records["LCAT_MC_POS_0122"]["ms2_conflict_flag"] == 0
    assert feat_records["LCAT_MC_POS_0122"]["n_spectra_core_AHigh"] == 2

    n_conf_feats = sum(1 for f in feat_records.values() if bool(f["ms2_conflict_flag"]))
    n_conf_specs = int(spec_df["ms2_conflict_flag"].astype(bool).sum())
    assert n_conf_feats == 231, f"Expected 231 remaining conflicted features (307 - 3 - 73), got {n_conf_feats}"
    assert n_conf_specs == 442, f"Expected 442 remaining conflicted spectra (527 - 5 - 80), got {n_conf_specs}"
    print(
        f"Stage 3 Cleared false conflicts on 73 features (71 Tier A + 2 Tier B; {len(cleared_sids)} spectra, "
        f"cleared {n_cleared_xcos_lt03} stale <0.30 cross-CE xcos -> n_unflagged_lt03_core=0); "
        f"remaining conflicts: {n_conf_feats} features / {n_conf_specs} spectra; "
        f"FCE upgrades: {len(fce_grade_upgrades)}, stale FCE hygiene synced: {len(fce_stale_hygiene_synced)}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # STAGE 3.5: RT-Free Same-Ion Multi-RT Consolidation (Exact Structures)
    # ------------------------------------------------------------------
    ion_merge_info = consolidate_rt_free_same_ions(
        comp_records=comp_records,
        feat_records=feat_records,
        spec_df=spec_df,
        fce_map=fce_map,
        manifest_csv=ION_MERGE_MANIFEST_CSV,
    )
    ion_retired_fids = set(ion_merge_info["retired_feature_ids"])
    ion_retired_cids = set(ion_merge_info["retired_compound_ids"])
    print(
        f"Stage 3.5 Consolidated {ion_merge_info['n_groups']} exact-structure same-ion multi-RT groups "
        f"(retired {ion_merge_info['retired_features_count']} features, "
        f"{ion_merge_info['retired_compounds_count']} compounds, "
        f"re-pointed {ion_merge_info['moved_spectra_count']} spectra, "
        f"moved {len(ion_merge_info['moved_siblings'])} sibling adducts; "
        f"excluded by safety gate: {len(ion_merge_info['excluded_groups'])}) -> {ION_MERGE_MANIFEST_CSV.name}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # STAGE 3.6: Curated Dual-Polarity Consolidation & rep_mz Primary-Ion Fixes
    # ------------------------------------------------------------------
    dual_pol_info = consolidate_dual_polarity_curated(
        comp_records=comp_records,
        feat_records=feat_records,
        manifest_csv=DUAL_POL_MERGE_MANIFEST_CSV,
    )
    dual_pol_retired_cids = set(dual_pol_info["retired_compound_ids"])
    print(
        f"Stage 3.6 Consolidated {dual_pol_info['n_groups']} dual-polarity compound groups "
        f"(retired {dual_pol_info['retired_compounds_count']} legacy compounds {dual_pol_info['retired_compound_ids']}, "
        f"re-parented {dual_pol_info['reparented_features_count']} Pos features with 100% feature_id preservation) "
        f"-> {DUAL_POL_MERGE_MANIFEST_CSV.name}",
        flush=True,
    )

    rep_mz_fix_log = []
    for cid, primary_fid in sorted(CURATED_REP_MZ_OVERRIDES.items()):
        assert cid in comp_records, f"rep_mz override compound missing: {cid}"
        assert primary_fid in feat_records, f"rep_mz override feature missing: {primary_fid}"
        pf = feat_records[primary_fid]
        assert pf["compound_id"] == cid, f"{primary_fid} does not belong to {cid}"
        assert pf["quality_grade"] == "A", f"rep_mz override feature {primary_fid} is not Grade A"
        old_rep_mz = float(comp_records[cid]["rep_mz"])
        new_rep_mz = float(pf["canonical_mz"])
        comp_records[cid]["rep_mz"] = new_rep_mz
        rep_mz_fix_log.append({
            "compound_id": cid,
            "primary_feature_id": primary_fid,
            "old_rep_mz": round(old_rep_mz, 5),
            "new_rep_mz": round(new_rep_mz, 5),
        })
        print(
            f"Stage 3.6 Fixed rep_mz on {cid} ({clean_str(comp_records[cid]['structural_name'])}): "
            f"{old_rep_mz:.5f} -> {new_rep_mz:.5f} ({primary_fid}, Grade {pf['quality_grade']} {pf['adduct']})",
            flush=True,
        )

    # ------------------------------------------------------------------
    # STAGE 3.7: External Case-Study Audit Curation Fixes (3 Entries)
    # ------------------------------------------------------------------
    # 1) LCAT_MC_CMP_1074 / LCAT_MC_POS_1077: SIRIUS CANOPUS Carboline alkaloids mislabel -> PDMS siloxane ion
    if "LCAT_MC_CMP_1074" in comp_records and "LCAT_MC_POS_1077" in feat_records:
        c1074 = comp_records["LCAT_MC_CMP_1074"]
        f1077 = feat_records["LCAT_MC_POS_1077"]
        c1074["structural_name"] = "PDMS siloxane fragment ion ([D5-CH3]+ / siloxane oligomer)"
        c1074["formula"] = "C9H26O5Si5"
        c1074["chemical_class"] = "polymer_PDMS_linear_ISF"
        c1074["sirius_canopus_class"] = ""
        c1074["annotation_source"] = "Manual_Audit_CaseStudy_v032"
        c1074["annotation_rationale"] = (
            "Corrected from SIRIUS CANOPUS Carboline alkaloids mislabel (default formula alphabet excluded Si): "
            "exact m/z 355.0702 (+0.8 ppm for C9H27O5Si5+), canonical PDMS fragments 285.01/91.06/73.05/268.98, "
            "KMD_PDMS_POS_005(Me2SiO), confirmed in PTFE/silicone septum positive control."
        )
        f1077["sirius_canopus_class"] = ""
        f1077["annotation_source"] = "Manual_Audit_CaseStudy_v032"
        f1077["annotation_rationale"] = c1074["annotation_rationale"]

    # 2) LCAT_E_CMP_0045 / LCAT_E_POS_0084: SIRIUS CANOPUS Cyclic peptides mislabel -> PPG-PEG ethoxylate surfactant
    if "LCAT_E_CMP_0045" in comp_records and "LCAT_E_POS_0084" in feat_records:
        c0045 = comp_records["LCAT_E_CMP_0045"]
        f0084 = feat_records["LCAT_E_POS_0084"]
        c0045["structural_name"] = "Fatty-alcohol PPG-PEG ethoxylate surfactant (C40H82O12)"
        c0045["formula"] = "C40H82O12"
        c0045["chemical_class"] = "surfactant_fatty_alcohol_ethoxylate"
        c0045["sirius_canopus_class"] = ""
        c0045["annotation_source"] = "Manual_Audit_CaseStudy_v032"
        c0045["annotation_rationale"] = (
            "Corrected from SIRIUS CANOPUS Cyclic peptides mislabel: exact m/z 772.6152 (+0.95 ppm for C40H82O12 "
            "[M+NH4]+; [M+H]+ 755.588), canonical PEG/ethoxylate ladder 89.06/133.09/177.11 and 341.34/385.37 "
            "(+44.026 Da), KMD_PEG_POS_072(C2H4O)."
        )
        f0084["sirius_canopus_class"] = ""
        f0084["annotation_source"] = "Manual_Audit_CaseStudy_v032"
        f0084["annotation_rationale"] = c0045["annotation_rationale"]

    # 3) LCAT_MC_CMP_0785 / LCAT_MC_POS_0788: 1-deoxyceramide Cer(m18:0_16:0) C34H69NO2 isomerism -> WARN_QUANT_INTERFERENCE
    if "LCAT_MC_CMP_0785" in comp_records and "LCAT_MC_POS_0788" in feat_records:
        c0785 = comp_records["LCAT_MC_CMP_0785"]
        c0785["is_endogenous_lipid_mimic"] = 1
        c0785["recommended_action"] = "WARN_QUANT_INTERFERENCE"
        c0785["endogenous_analogue_status"] = "CONFIRMED_ENDOGENOUS_MIMIC"
        base_rat = clean_str(c0785.get("annotation_rationale", ""))
        c0785["annotation_rationale"] = (
            f"{base_rat} Promoted to WARN_QUANT_INTERFERENCE: genuine C34H69NO2 isomerism with endogenous "
            "1-deoxyceramide Cer(m18:0_16:0) sharing diagnostic m/z 268.30/286.31 fragments."
        ).strip()

    # ------------------------------------------------------------------
    # STAGE 4: Reconcile Compounds, Enforce Hard Invariants & Export
    # ------------------------------------------------------------------
    feats_by_cid = defaultdict(list)
    for f in feat_records.values():
        feats_by_cid[f["compound_id"]].append(f)

    active_cids = [cid for cid in comp_records if cid in feats_by_cid]
    assert len(active_cids) == len(comp_records), "Orphan compound detected!"
    expected_e_cmps = v013_e_cmp_ids - ion_retired_cids - dual_pol_retired_cids
    expected_e_feats = v013_e_feat_ids - ion_retired_fids
    expected_paper_feats = v031_paper_feat_ids - ion_retired_fids
    assert {c for c in active_cids if str(c).startswith("LCAT_E_CMP_")} == expected_e_cmps, "v0.1.3 LCAT_E_CMP_* drift!"
    assert expected_e_feats.issubset(set(feat_records.keys())), "v0.1.3 LCAT_E_* feature drift!"
    assert expected_paper_feats.issubset(set(feat_records.keys())), "Original paper feature drift!"
    assert v031_corning_feat_ids.issubset(set(feat_records.keys())), "Corning feature drift!"
    assert v031_feat_ids - set(feat_records.keys()) == (retired_fids | ion_retired_fids), "Feature retirement delta mismatch!"
    assert set(feat_records.keys()) - v031_feat_ids == set(), "Unexpected new feature IDs!"

    touched_cids = (
        propagated_cids
        | {feat_records[fid]["compound_id"] for fid in touched_spectral_fids if fid in feat_records}
        | set(ion_merge_info["touched_compound_ids"])
        | set(dual_pol_info["surviving_compound_ids"])
        | set(CURATED_REP_MZ_OVERRIDES.keys())
    )

    for cid in active_cids:
        flist = feats_by_cid[cid]
        c = comp_records[cid]
        if cid in touched_cids:
            c["quality_grade"] = max((f["quality_grade"] for f in flist), key=lambda g: GRADE_RANK.get(g, 0))
            c["library_role"] = max((f["library_role"] for f in flist), key=lambda r: ROLE_RANK.get(r, 0))

        # Strict action precedence & hard invariants across ALL compounds
        all_acts = [c["recommended_action"]] + [f["recommended_action"] for f in flist]
        if c["is_endogenous_lipid_mimic"]:
            all_acts.append("WARN_QUANT_INTERFERENCE")
        if c["solvent_overlap_flag"]:
            all_acts.append("EXCLUDE_SOLVENT_BACKGROUND")
        best_act = max(all_acts, key=lambda a: ACTION_PRECEDENCE[a])

        # Hard Policy A2 guard: ZERO new non-L1/L2a promotions to EXCLUDE_CONFIRMED_EXOGENOUS
        if best_act == "EXCLUDE_CONFIRMED_EXOGENOUS" and cid not in v031_exog_cmp_ids:
            raise AssertionError(f"POLICY A2 VIOLATION: unexpected new EXOG compound {cid} ({c['schymanski_level']})")

        # Hard Schymanski formula guard: 0 empty formulas on L1/L2a/L2b/L4
        if c["schymanski_level"] in ("Level_1", "Level_2a", "Level_2b", "Level_4"):
            assert clean_str(c.get("formula", "")), f"Empty formula on {cid} ({c['schymanski_level']})"

        c["recommended_action"] = best_act
        c["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[best_act]
        c["is_endogenous_lipid_mimic"] = 1 if (best_act == "WARN_QUANT_INTERFERENCE") else 0
        # Ion-level Schymanski guard: Grade D (MS1-only) cannot be Level_1 / Level_2a -> cap at Level_2b
        if all(f["quality_grade"] == "D" for f in flist) and c["schymanski_level"] in ("Level_1", "Level_2a"):
            c["schymanski_level"] = "Level_2b"
        for f in flist:
            f["recommended_action"] = best_act
            f["endogenous_analogue_status"] = ACTION_TO_ENDO_STATUS[best_act]
            f["is_endogenous_lipid_mimic"] = 1 if (best_act == "WARN_QUANT_INTERFERENCE") else 0
            if f["quality_grade"] == "D" and c["schymanski_level"] in ("Level_1", "Level_2a"):
                f["schymanski_level"] = "Level_2b"
            else:
                f["schymanski_level"] = c["schymanski_level"]

    # Sync spectra.recommended_action
    feat_act_map = {fid: f["recommended_action"] for fid, f in feat_records.items()}
    spec_df["recommended_action"] = spec_df["feature_id"].map(feat_act_map)

    # Assemble clean DataFrames preserving exact v0.3.1 column order
    comp_cols = list(comp_df.columns)
    feat_cols = list(feat_df.columns)
    spec_cols = list(spec_df.columns)
    fce_cols = list(fce_df.columns)

    comp_df_out = pd.DataFrame([comp_records[cid] for cid in active_cids])[comp_cols].sort_values("compound_id").reset_index(drop=True)
    feat_df_out = pd.DataFrame(list(feat_records.values()))[feat_cols].sort_values("feature_id").reset_index(drop=True)
    primary_df_out = feat_df_out[feat_df_out["library_role"].isin(["PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED"])].reset_index(drop=True)
    cand_df_out = feat_df_out[feat_df_out["library_role"] == "CANDIDATE_MS1_POOL"].reset_index(drop=True)
    spec_df_out = spec_df[spec_cols].sort_values("spectrum_id").reset_index(drop=True)
    fce_df_out = pd.DataFrame(list(fce_map.values()))[fce_cols].sort_values(["feature_id", "container"]).reset_index(drop=True)
    quar_df_out = quar_df.copy()

    # Fill string columns cleanly (0 literal NaN)
    for df_c in (comp_df_out, feat_df_out, primary_df_out, cand_df_out):
        for col in df_c.columns:
            if df_c[col].dtype == object:
                df_c[col] = df_c[col].fillna("").astype(str)

    # Verify Corning invariants preserved
    cor_sp_out = spec_df_out[spec_df_out["source_spectrum_id"].astype(str).str.startswith("CORN2023_")]
    assert int(((cor_sp_out["quality_tier"] == "A_High") & (~cor_sp_out["ms2_conflict_flag"].astype(bool))).sum()) == 0
    assert int(cor_sp_out["quality_tier"].isin(EXTENDED_TIERS).sum()) == 15

    # Verify Irgafos 168 Example search window (647.4596 +/- 10 ppm) has ONLY LCAT_E_POS_0001 in primary_ms2_features
    irg_hits = primary_df_out[
        (primary_df_out["polarity"] == "Pos")
        & ((primary_df_out["canonical_mz"] - 647.4596).abs() / 647.4596 * 1e6 <= 10.0)
    ]["feature_id"].tolist()
    assert irg_hits == ["LCAT_E_POS_0001"], f"Expected only LCAT_E_POS_0001 near 647.4596, got {irg_hits}"

    print(
        f"Final {VERSION} counts: compounds={len(comp_df_out)}, features={len(feat_df_out)} "
        f"(Primary={len(primary_df_out)}, Cand={len(cand_df_out)}), spectra={len(spec_df_out)}, "
        f"quar={len(quar_df_out)}, fce={len(fce_df_out)}, l1_std={len(l1_std_df)}",
        flush=True,
    )
    print(f"Schymanski (compounds):     {comp_df_out['schymanski_level'].value_counts().to_dict()}", flush=True)
    print(f"Schymanski (primary MS2):   {primary_df_out['schymanski_level'].value_counts().to_dict()}", flush=True)
    print(f"Quality grades (features):  {feat_df_out['quality_grade'].value_counts().sort_index().to_dict()}", flush=True)
    print(f"Actions (compounds):        {comp_df_out['recommended_action'].value_counts().to_dict()}", flush=True)
    print(f"Actions (features):         {feat_df_out['recommended_action'].value_counts().to_dict()}", flush=True)

    # Export 8 tables (Parquet + CSV + SQLite)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    LIBS_DIR.mkdir(parents=True, exist_ok=True)
    tables = [
        ("compounds", comp_df_out),
        ("features", feat_df_out),
        ("primary_ms2_features", primary_df_out),
        ("ms1_candidate_pool", cand_df_out),
        ("spectra", spec_df_out),
        ("quarantine_artifacts", quar_df_out),
        ("feature_container_evidence", fce_df_out),
        ("level1_authentic_standards", l1_std_df),
    ]
    for name, df in tables:
        df.to_parquet(TABLES_DIR / f"{name}.parquet", index=False)
        df.to_csv(TABLES_DIR / f"{name}.csv", index=False)

    # Re-create SQLite with identical DDL to v0.3.1
    if SQLITE_PATH.exists():
        SQLITE_PATH.unlink()
    conn_src = sqlite3.connect(f"file:{snap_sql}?mode=ro", uri=True)
    ddl_rows = conn_src.execute(
        "SELECT sql FROM sqlite_master WHERE type IN ('table','index') AND sql IS NOT NULL AND name NOT LIKE 'sqlite_%'"
    ).fetchall()
    conn_src.close()

    conn = sqlite3.connect(str(SQLITE_PATH))
    conn.execute("PRAGMA foreign_keys = ON;")
    for (ddl,) in ddl_rows:
        conn.execute(ddl)
    for name, df in tables:
        df.to_sql(name, conn, if_exists="append", index=False)

    # Clean sanitized library_metadata (inherits v0.3.1 public schema, zero private keys)
    meta_kv = [
        ("version", VERSION),
        ("baseline_version", BASELINE_VERSION),
        ("containers", "Eppendorf;Fisher;Axygen;Corning"),
        ("corning_positioning", "Legacy 2023 Single-Platform Bruker CSV Reference (Grade C Extended / Grade D Candidate ONLY; 0 Corning-origin spectra in Core_AHigh)"),
        ("policy_a2", "Strict Schymanski Level_1/Level_2a only for new EXCLUDE_CONFIRMED_EXOGENOUS promotions; Level_2b/3/4/5 synthetic leachables remain EXCLUDE_UNANNOTATED_LEACHABLE"),
        ("policy_a3", "Conservative same-container Fisher/Axygen co-elution adduct grouping (<=0.10m, <=5ppm, 0 legacy LCAT_E_CMP_* merges)"),
        ("policy_a4", "Explicit elution_profile (continuous_bleed vs chromatographic_peak) plus dual-evidence monotonic post-peak tail consolidation (23 verified tails retired in v0.3.2)"),
        ("nist_redistribution_policy", "ZERO NIST spectra redistributed; GNPS_NIST14_READONLY appears only as read-only annotation provenance metadata"),
        ("build_timestamp_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
        ("n_compounds", str(len(comp_df_out))),
        ("n_features", str(len(feat_df_out))),
        ("n_primary_ms2_features", str(len(primary_df_out))),
        ("n_ms1_candidate_pool", str(len(cand_df_out))),
        ("n_spectra", str(len(spec_df_out))),
        ("n_quarantine", str(len(quar_df_out))),
        ("n_feature_container_evidence", str(len(fce_df_out))),
        ("n_level1_authentic_standards", str(len(l1_std_df))),
    ]
    conn.executemany("INSERT INTO library_metadata(key, value) VALUES (?, ?)", meta_kv)
    conn.commit()
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    ic_res = conn.execute("PRAGMA integrity_check;").fetchone()[0]
    conn.close()
    assert len(fk_err) == 0, f"SQLite FK violations: {fk_err[:5]}"
    assert ic_res == "ok", f"SQLite integrity_check failed: {ic_res}"
    print("SQLite written (8 tables) & PRAGMA foreign_key_check = 0 violations!", flush=True)

    # Export MSP & MGF (Pos/Neg Core + Extended + Quarantine + Level1_Authentic_Standards)
    feat_map = feat_df_out.set_index("feature_id").to_dict("index")
    comp_map = comp_df_out.set_index("compound_id").to_dict("index")
    lib_counts = {}
    for pol, pol_full in [("Pos", "Positive"), ("Neg", "Negative")]:
        pspec = spec_df_out[spec_df_out["polarity"] == pol]
        core = pspec[(pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"].astype(bool))]
        ext = pspec[pspec["quality_tier"].isin(EXTENDED_TIERS)]

        n_core = write_standard_msp_and_mgf(
            core, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Core_AHigh.mgf",
            pol_full,
        )
        n_ext = write_standard_msp_and_mgf(
            ext, feat_map, comp_map,
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.msp",
            LIBS_DIR / f"LipidCAT_{VERSION}_{pol}_Extended.mgf",
            pol_full,
        )
        lib_counts[f"{pol}_Core_AHigh"] = n_core
        lib_counts[f"{pol}_Extended"] = n_ext
        print(f"  Exported {pol}: Core_AHigh={n_core}, Extended={n_ext} (MSP+MGF)", flush=True)

    qmsp_v032 = qmsp_v031_txt.replace(f"VERSION={BASELINE_VERSION}", f"VERSION={VERSION}")
    (LIBS_DIR / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp").write_text(qmsp_v032, encoding="utf-8", newline="\n")
    lib_counts["Quarantine_RingingArtifacts_MSP"] = qmsp_v032.count("NAME:")

    n_l1_exp = write_level1_standards_msp_and_mgf(
        l1_std_df,
        LIBS_DIR / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.msp",
        LIBS_DIR / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.mgf",
    )
    lib_counts["Level1_Authentic_Standards"] = n_l1_exp
    print(f"  Exported Supplementary Level1_Authentic_Standards: {n_l1_exp} (MSP+MGF)", flush=True)

    # Remove stale v0.3.1 artifacts in ref_db/ (do NOT touch ref_db/audit/*0_3_1* — owned by db-auditor)
    removed_v031 = []
    if not args.keep_v031_files:
        for old_p in [
            REF_DB_ROOT / "lipid_cat_v0.3.1.sqlite",
            REF_DB_ROOT / "build_summary_v0.3.1.json",
            REF_DB_ROOT / "web_bundle_v0.3.1.json.gz",
            *sorted(LIBS_DIR.glob("LipidCAT_v0.3.1_*")),
        ]:
            if old_p.exists():
                old_p.unlink()
                removed_v031.append(old_p.name)
        print(f"  Cleaned stale v0.3.1 ref_db artifacts: {len(removed_v031)} files", flush=True)

    # Write build_summary_v0.3.2.json (clean public metadata, zero private paths)
    summary = {
        "version": VERSION,
        "baseline_version": BASELINE_VERSION,
        "counts": {
            "compounds": int(len(comp_df_out)),
            "features": int(len(feat_df_out)),
            "features_pos": int((feat_df_out["polarity"] == "Pos").sum()),
            "features_neg": int((feat_df_out["polarity"] == "Neg").sum()),
            "primary_ms2_features": int(len(primary_df_out)),
            "ms1_candidate_pool": int(len(cand_df_out)),
            "spectra": int(len(spec_df_out)),
            "quarantine_artifacts": int(len(quar_df_out)),
            "feature_container_evidence": int(len(fce_df_out)),
            "level1_authentic_standards": int(len(l1_std_df)),
        },
        "schymanski_compounds": comp_df_out["schymanski_level"].value_counts().to_dict(),
        "schymanski_features": feat_df_out["schymanski_level"].value_counts().to_dict(),
        "schymanski_primary_ms2": primary_df_out["schymanski_level"].value_counts().to_dict(),
        "quality_grades_features": feat_df_out["quality_grade"].value_counts().sort_index().to_dict(),
        "quality_grades_compounds": comp_df_out["quality_grade"].value_counts().sort_index().to_dict(),
        "actions_compounds": comp_df_out["recommended_action"].value_counts().to_dict(),
        "actions_features": feat_df_out["recommended_action"].value_counts().to_dict(),
        "actions_spectra": spec_df_out["recommended_action"].value_counts().to_dict(),
        "elution_profile_features": feat_df_out["elution_profile"].value_counts().to_dict(),
        "elution_profile_primary_ms2": primary_df_out["elution_profile"].value_counts().to_dict(),
        "sirius_canopus_annotated_features": int((feat_df_out["sirius_canopus_class"] != "").sum()),
        "sirius_canopus_annotated_primary_ms2": int((primary_df_out["sirius_canopus_class"] != "").sum()),
        "spectra_tiers": spec_df_out["quality_tier"].value_counts().to_dict(),
        "ms2_conflicts": {
            "conflicted_features": int(n_conf_feats),
            "conflicted_spectra": int(n_conf_specs),
            "cleared_tier_a_features": len(TIER_A_CLEAR_SPECS),
            "cleared_tier_b_features": len(TIER_B_CLEAR_SPECS),
            "cleared_spectra_total": len(cleared_sids),
            "retired_conflicted_features": 3,
            "retired_conflicted_spectra": 5,
        },
        "v032_curation_summary": {
            "tail_consolidation": {
                "retired_features_count": len(retired_fids),
                "retired_compounds_count": len(retired_cids),
                "retired_spectra_count": n_retired_spectra_total,
                "retired_fce_count": n_retired_fce_total,
                "retired_feature_ids": sorted(retired_fids),
                "irgafos168_tails_retired": ["LCAT_MC_POS_0956", "LCAT_MC_POS_2828"],
                "ox_irgafos168_dimer_tails_retired": ["LCAT_MC_POS_5505", "LCAT_MC_POS_5506", "LCAT_MC_POS_5507"],
                "protected_butylparaben_isomer": "LCAT_MC_POS_0099",
            },
            "annotation_propagation": {
                "direct_targets_count": len(propagated_fids),
                "tier1_level1_2a_count": sum(1 for p in PROPAGATION_SPECS if p["tier"] == "Tier1_L1_L2a"),
                "tier2_level2b_count": sum(1 for p in PROPAGATION_SPECS if p["tier"] == "Tier2_L2b"),
                "compounds_promoted_to_level2b": len(propagated_cids),
                "coeluting_compound_siblings_synced": propagated_sibling_fids,
                "total_features_promoted_to_level2b": len(propagated_fids) + len(propagated_sibling_fids),
                "warn_quant_interference_compounds": n_prop_warn_cmp,
                "warn_quant_interference_features": n_prop_warn_cmp + len(propagated_sibling_fids),
                "exogenous_level2b_compounds": n_prop_exog_cmp,
                "policy_a2_new_exog_promotions": 0,
                "propagated_details": prop_log,
            },
            "false_conflict_cleanup": {
                "tier_a_cleared_features": len(TIER_A_CLEAR_SPECS),
                "tier_b_cleared_features": sorted(TIER_B_CLEAR_SPECS.keys()),
                "cleared_spectra_count": len(cleared_sids),
                "cleared_stale_cross_ce_xcos_lt03": n_cleared_xcos_lt03,
                "unflagged_core_xcos_lt03": n_unflagged_lt03_core,
                "restored_to_grade_a_core": ["LCAT_MC_POS_0122", "LCAT_MC_POS_0180"],
                "fce_grade_upgrades": [
                    {"feature_id": r[0], "container": r[1], "old_grade": r[2], "new_grade": r[3]}
                    for r in fce_grade_upgrades
                ],
                "fce_stale_hygiene_synced": [
                    {"feature_id": r[0], "container": r[1], "old_has_ms2": r[2], "old_grade": r[3], "new_has_ms2": r[4], "new_grade": r[5]}
                    for r in fce_stale_hygiene_synced
                ],
            },
            "rt_free_same_ion_merge": {
                "merged_groups_count": ion_merge_info["n_groups"],
                "retired_features_count": ion_merge_info["retired_features_count"],
                "retired_compounds_count": ion_merge_info["retired_compounds_count"],
                "moved_spectra_count": ion_merge_info["moved_spectra_count"],
                "moved_siblings": ion_merge_info["moved_siblings"],
                "retired_feature_ids": ion_merge_info["retired_feature_ids"],
                "retired_compound_ids": ion_merge_info["retired_compound_ids"],
                "surviving_feature_ids": ion_merge_info["surviving_feature_ids"],
                "excluded_by_safety_gate": ion_merge_info["excluded_groups"],
            },
            "dual_polarity_merge": {
                "merged_groups_count": dual_pol_info["n_groups"],
                "retired_compounds_count": dual_pol_info["retired_compounds_count"],
                "reparented_features_count": dual_pol_info["reparented_features_count"],
                "retired_compound_ids": dual_pol_info["retired_compound_ids"],
                "surviving_compound_ids": dual_pol_info["surviving_compound_ids"],
                "reparented_feature_ids": dual_pol_info["reparented_feature_ids"],
                "manifest_rows": dual_pol_info["manifest_rows"],
            },
            "rep_mz_overrides": rep_mz_fix_log,
        },
        "library_exports": lib_counts,
        "removed_v031_artifacts": removed_v031,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(REF_DB_ROOT / f"build_summary_{VERSION}.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\nLipidCAT {VERSION} build finished cleanly in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
