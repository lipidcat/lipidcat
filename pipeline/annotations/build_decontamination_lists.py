import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os, re
import numpy as np
import pandas as pd

OUT_DIR = str(_REPO_ROOT / "processed_data/lipid_cat_eppendorf_v1/inputs")
os.makedirs(OUT_DIR, exist_ok=True)

UBQ_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
NEW_POS_CSV = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/audit/newly_discovered_pos_ge3_platforms.csv")
NEW_NEG_CSV = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/audit/newly_discovered_neg_ge3_platforms.csv")

# Exact IUPAC monoisotopic atomic masses
MASS = {
    "C": 12.0,
    "H": 1.00782503223,
    "D": 2.01410177812,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "P": 30.97376199842,
    "S": 31.9720711744,
    "Na": 22.9897692820,
    "K": 38.9637064864,
    "Cl": 34.968852682,
}
E_MASS = 0.000548579909
C13_SHIFT = 1.00335483507

def exact_mass(formula):
    tot = 0.0
    for el, cnt in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        tot += MASS[el] * (int(cnt) if cnt else 1)
    return tot

# Adduct mass transforms (neutral mass M -> ion m/z)
H = MASS["H"]
N = MASS["N"]
O = MASS["O"]
C = MASS["C"]
Na = MASS["Na"]
K = MASS["K"]
Cl = MASS["Cl"]

POS_ADDUCTS = [
    ("[M+H]+",        lambda M: M + H - E_MASS),
    ("[M+NH4]+",      lambda M: M + N + 4 * H - E_MASS),
    ("[M+Na]+",       lambda M: M + Na - E_MASS),
    ("[M+K]+",        lambda M: M + K - E_MASS),
    ("[M-H2O+H]+",    lambda M: M - (2 * H + O) + H - E_MASS),
    ("[M+ACN+H]+",    lambda M: M + 2 * C + 3 * H + N + H - E_MASS),
    ("[M+ACN+Na]+",   lambda M: M + 2 * C + 3 * H + N + Na - E_MASS),
    ("[2M+H]+",       lambda M: 2 * M + H - E_MASS),
    ("[2M+NH4]+",     lambda M: 2 * M + N + 4 * H - E_MASS),
    ("[2M+Na]+",      lambda M: 2 * M + Na - E_MASS),
]
NEG_ADDUCTS = [
    ("[M-H]-",        lambda M: M - H + E_MASS),
    ("[M+HCOO]-",     lambda M: M + C + H + 2 * O + E_MASS),
    ("[M+CH3COO]-",   lambda M: M + 2 * C + 3 * H + 2 * O + E_MASS),
    ("[M+Cl]-",       lambda M: M + Cl + E_MASS),
    ("[M-CH3]-",      lambda M: M - (C + 3 * H) + E_MASS),
    ("[2M-H]-",       lambda M: 2 * M - H + E_MASS),
]

# Primary monoisotopic adducts for which 13C M+1 and M+2 isotopologues are high-abundance
ISO_POS_ADDUCTS = {"[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+", "[M-H2O+H]+"}
ISO_NEG_ADDUCTS = {"[M-H]-", "[M+HCOO]-"}

def build_splash_table():
    # All 14 Avanti SPLASH Lipidomix (330707) standards from Paper SI2 Table S20
    # Verified exact monoisotopic formulas against Table S20 +ESI & -ESI primary m/z to <=0.05 mDa
    splash_defs = [
        # (name, canonical_name, formula, s20_pos_mz, s20_pos_adduct, s20_neg_mz, s20_neg_adduct, avg_rt_min, rsd_pct, used_rt_std)
        ("LPC 18:1(d7)",         "LPC 18:1(d7)",           "C26H45D7NO7P",  529.3994, "[M+H]+",   573.3903, "[M+HCOO]-", 4.8492, 0.79, True),
        ("LPE 18:1(d7)",         "LPE 18:1(d7)",           "C23H39D7NO7P",  487.3524, "[M+H]+",   485.3379, "[M-H]-",    4.9404, 0.79, False),
        ("MG 18:1(d7)",          "MG 18:1(d7)",            "C21H33D7O4",    364.3429, "[M+H]+",   408.3348, "[M+HCOO]-", 5.9118, 1.10, True),
        ("PI 15:0-181(d7)",      "PI 15:0-18:1(d7)",       "C42H72D7O13P",  847.6036, "[M+NH4]+", 828.5625, "[M-H]-",   10.8613, 0.14, True),
        ("PS 15:0-181(d7)",      "PS 15:0-18:1(d7)",       "C39H67D7NO10P", 755.5562, "[M+H]+",   753.5417, "[M-H]-",   11.0730, 0.51, False),
        ("PG 15:0-181(d7)",      "PG 15:0-18:1(d7)",       "C39H68D7O10P",  759.5875, "[M+NH4]+", 740.5464, "[M-H]-",   11.1714, 0.12, True),
        ("Cholesterol (d7)",     "Cholesterol(d7)",        "C27H39D7O",     394.4061, "[M+H]+",   np.nan,   "",         11.4532, 0.47, False),
        ("PA 15:0-181(d7)",      "PA 15:0-18:1(d7)",       "C36H62D7O8P",   685.5508, "[M+NH4]+", 666.5097, "[M-H]-",   11.7500, 2.26, False),
        ("SM 18:1;O2(d9)",       "SM d18:1/18:1(d9)",      "C41H72D9N2O6P", 738.6470, "[M+H]+",   782.6379, "[M+HCOO]-",11.9243, 0.38, True),
        ("PC 15:0-18:1(d7)",     "PC 15:0-18:1(d7)",       "C41H73D7NO8P",  753.6134, "[M+H]+",   797.6043, "[M+HCOO]-",12.7481, 0.29, True),
        ("PE 15:0-18:1(d7)",     "PE 15:0-18:1(d7)",       "C38H67D7NO8P",  711.5664, "[M+H]+",   709.5519, "[M-H]-",   13.0688, 0.28, False),
        ("DG 15:0-181(d7)",      "DG 15:0-18:1(d7)",       "C36H61D7O5",    605.5844, "[M+NH4]+", 632.5488, "[M+HCOO]-",15.7800, 0.22, True),
        ("TG 15:0-181(d7)-15:0", "TG 15:0-18:1(d7)-15:0",  "C51H89D7O6",    829.7985, "[M+NH4]+", np.nan,   "",         21.2428, 0.26, True),
        ("CE 18:1(d7)",          "CE 18:1(d7)",            "C45H71D7O2",    675.6779, "[M+NH4]+", np.nan,   "",         22.0807, 0.07, True),
    ]

    rows = []
    for s20_name, canon_name, form, s20_pmz, s20_pad, s20_nmz, s20_nad, rt, rsd, used_std in splash_defs:
        M = exact_mass(form)
        # Verify primary Table S20 matches!
        p_check = dict(POS_ADDUCTS)[s20_pad](M)
        assert abs(p_check - s20_pmz) < 0.0015, f"Pos mismatch for {canon_name}: {p_check} vs {s20_pmz}"
        if pd.notna(s20_nmz):
            n_check = dict(NEG_ADDUCTS)[s20_nad](M)
            assert abs(n_check - s20_nmz) < 0.0015, f"Neg mismatch for {canon_name}: {n_check} vs {s20_nmz}"

        for ad_name, fn in POS_ADDUCTS:
            mz = fn(M)
            rows.append({
                "standard_name": canon_name,
                "table_s20_name": s20_name,
                "neutral_formula": form,
                "neutral_exact_mass": round(M, 5),
                "polarity": "Pos",
                "adduct": ad_name,
                "isotopologue_type": "M0",
                "theoretical_mz": round(mz, 5),
                "table_s20_primary_mz": s20_pmz if ad_name == s20_pad else np.nan,
                "is_primary_s20_adduct": (ad_name == s20_pad),
                "avg_rt_dionex_min": rt,
                "rt_rsd_pct": rsd,
                "used_for_rt_standardization": used_std,
            })
            if ad_name in ISO_POS_ADDUCTS:
                for iso_k in (1, 2):
                    rows.append({
                        "standard_name": canon_name,
                        "table_s20_name": s20_name,
                        "neutral_formula": form,
                        "neutral_exact_mass": round(M, 5),
                        "polarity": "Pos",
                        "adduct": f"{ad_name}_13C_M+{iso_k}",
                        "isotopologue_type": f"M+{iso_k}_13C",
                        "theoretical_mz": round(mz + iso_k * C13_SHIFT, 5),
                        "table_s20_primary_mz": np.nan,
                        "is_primary_s20_adduct": False,
                        "avg_rt_dionex_min": rt,
                        "rt_rsd_pct": rsd,
                        "used_for_rt_standardization": used_std,
                    })
        # Common high-abundance Pos in-source fragments for SPLASH lipids (TG/DG acyl loss, CE/Chol cholestadiene, PL DG-H2O)
        fa15_0 = exact_mass("C15H30O2")
        fa18_1d7 = exact_mass("C18H27D7O2")
        dg_d7_h2o = exact_mass("C36H61D7O5") - (2 * H + O) + H - E_MASS
        chol_d7_frag = exact_mass("C27H38D7") - E_MASS
        insource_pos = []
        if canon_name.startswith("TG ") or canon_name.startswith("DG "):
            insource_pos.append(("[M-FA15:0+H]+", M - fa15_0 + H - E_MASS))
            insource_pos.append(("[M-FA18:1(d7)+H]+", M - fa18_1d7 + H - E_MASS))
        if canon_name.startswith("CE "):
            insource_pos.append(("[Chol(d7)-H2O+H]+", chol_d7_frag))
        if any(canon_name.startswith(p) for p in ("PC ", "PE ", "PG ", "PI ", "PS ", "PA ")):
            insource_pos.append(("[DG_15:0_18:1(d7)-H2O+H]+", dg_d7_h2o))
        for frag_name, fmz in insource_pos:
            rows.append({
                "standard_name": canon_name,
                "table_s20_name": s20_name,
                "neutral_formula": form,
                "neutral_exact_mass": round(M, 5),
                "polarity": "Pos",
                "adduct": frag_name,
                "isotopologue_type": "InSource_Fragment",
                "theoretical_mz": round(fmz, 5),
                "table_s20_primary_mz": np.nan,
                "is_primary_s20_adduct": False,
                "avg_rt_dionex_min": rt,
                "rt_rsd_pct": rsd,
                "used_for_rt_standardization": used_std,
            })
        for ad_name, fn in NEG_ADDUCTS:
            mz = fn(M)
            rows.append({
                "standard_name": canon_name,
                "table_s20_name": s20_name,
                "neutral_formula": form,
                "neutral_exact_mass": round(M, 5),
                "polarity": "Neg",
                "adduct": ad_name,
                "isotopologue_type": "M0",
                "theoretical_mz": round(mz, 5),
                "table_s20_primary_mz": s20_nmz if (ad_name == s20_nad and pd.notna(s20_nmz)) else np.nan,
                "is_primary_s20_adduct": (ad_name == s20_nad and pd.notna(s20_nmz)),
                "avg_rt_dionex_min": rt,
                "rt_rsd_pct": rsd,
                "used_for_rt_standardization": used_std,
            })
            if ad_name in ISO_NEG_ADDUCTS:
                for iso_k in (1, 2):
                    rows.append({
                        "standard_name": canon_name,
                        "table_s20_name": s20_name,
                        "neutral_formula": form,
                        "neutral_exact_mass": round(M, 5),
                        "polarity": "Neg",
                        "adduct": f"{ad_name}_13C_M+{iso_k}",
                        "isotopologue_type": f"M+{iso_k}_13C",
                        "theoretical_mz": round(mz + iso_k * C13_SHIFT, 5),
                        "table_s20_primary_mz": np.nan,
                        "is_primary_s20_adduct": False,
                        "avg_rt_dionex_min": rt,
                        "rt_rsd_pct": rsd,
                        "used_for_rt_standardization": used_std,
                    })

    sdf = pd.DataFrame(rows)
    out_p = os.path.join(OUT_DIR, "splash_standards_all_adducts.csv")
    sdf.to_csv(out_p, index=False)
    print(f"Saved {out_p}: {sdf['standard_name'].nunique()} SPLASH standards, {len(sdf)} adduct rows ({(sdf['polarity']=='Pos').sum()} Pos + {(sdf['polarity']=='Neg').sum()} Neg)")
    return sdf

def build_solvent_table():
    # Exact transcription from 2024_Canez-Li_AnalChem_Labware-Contamination-Extraction_SI1.pdf
    # Tables S1 (CHCl3, pp. S39-S41: 93 Pos + 7 Neg = 100),
    # S2 (MeOH, p. S42: 22 unique Pos + 0 Neg = 22; published row 23 duplicates row 1 199.1684 @ 3.9),
    # S3 (H2O, p. S43: 30 Pos + 2 Neg = 32).
    # Format per tuple: (mz, rt_min, avg_std_5mL, avg_abs_5mL, avg_abs_1mL, fold_change)
    s1_pos = [
        # Page S39 (35 rows)
        (678.4765, 4.2, 1.34E+00, 2.02E+06, 6.54E+05, 3.3),
        (722.5021, 4.2, 1.32E+00, 1.98E+06, 7.43E+05, 2.8),
        (634.4504, 4.2, 1.09E+00, 1.67E+06, 4.65E+05, 3.7),
        (766.5289, 4.1, 9.87E-01, 1.51E+06, 6.64E+05, 2.4),
        (590.4254, 4.2, 8.07E-01, 1.23E+06, 3.10E+05, 4.1),
        (546.3977, 4.2, 5.62E-01, 8.66E+05, 2.05E+05, 4.3),
        (810.5547, 4.1, 5.37E-01, 8.26E+05, 4.21E+05, 2.0),
        (419.3146, 8.2, 4.41E-01, 6.85E+05, 1.61E+05, 4.3),
        (502.3720, 4.3, 3.45E-01, 5.33E+05, 1.20E+05, 4.5),
        (614.4452, 4.0, 3.21E-01, 4.86E+05, 1.47E+05, 3.5),
        (441.2969, 8.3, 3.29E-01, 4.57E+05, 1.09E+05, 4.4),
        (658.4721, 4.0, 2.93E-01, 4.40E+05, 1.51E+05, 3.1),
        (441.2962, 8.3, 2.97E-01, 4.12E+05, 9.35E+04, 4.6),
        (570.4195, 4.0, 2.13E-01, 3.24E+05, 8.51E+04, 4.0),
        (702.4970, 4.0, 1.91E-01, 2.88E+05, 1.14E+05, 2.7),
        (526.3931, 4.1, 1.75E-01, 2.71E+05, 6.38E+04, 4.3),
        (458.3464, 4.3, 1.42E-01, 2.20E+05, 4.97E+04, 4.5),
        (796.6129, 8.2, 1.39E-01, 2.13E+05, 5.57E+04, 3.9),
        (752.5862, 8.5, 1.43E-01, 1.99E+05, 4.83E+04, 4.2),
        (642.4766, 4.9, 1.25E-01, 1.88E+05, 5.79E+04, 3.4),
        (840.6393, 8.1, 1.14E-01, 1.76E+05, 5.26E+04, 3.4),
        (391.2840, 7.1, 1.15E-01, 1.76E+05, 6.65E+04, 2.7),
        (598.4505, 4.9, 1.14E-01, 1.73E+05, 4.51E+04, 4.0),
        (686.5029, 4.9, 1.14E-01, 1.72E+05, 6.00E+04, 3.0),
        (175.0972, 1.2, 1.07E-01, 1.67E+05, 8.02E+04, 2.1),
        (708.5611, 8.8, 1.16E-01, 1.62E+05, 3.79E+04, 4.4),
        (485.3454, 4.3, 9.57E-02, 1.50E+05, 3.47E+04, 4.3),
        (746.5232, 4.0, 9.81E-02, 1.49E+05, 7.04E+04, 2.2),
        (824.6434, 9.7, 9.97E-02, 1.39E+05, 3.34E+04, 4.3),
        (780.6184, 9.9, 1.00E-01, 1.39E+05, 3.19E+04, 4.5),
        (327.2020, 1.1, 8.61E-02, 1.31E+05, 5.75E+04, 2.4),
        (219.1227, 1.2, 8.46E-02, 1.30E+05, 4.93E+04, 2.7),
        (884.6668, 7.9, 8.10E-02, 1.24E+05, 4.35E+04, 2.9),
        (554.4247, 5.0, 7.80E-02, 1.19E+05, 2.95E+04, 4.2),
        (529.3731, 4.2, 7.21E-02, 1.12E+05, 2.92E+04, 3.9),
        # Page S40 (44 rows)
        (340.2598, 1.1, 7.21E-02, 1.12E+05, 2.58E+04, 4.4),
        (670.5092, 5.8, 7.34E-02, 1.11E+05, 4.12E+04, 2.8),
        (730.5304, 4.8, 7.24E-02, 1.10E+05, 4.40E+04, 2.6),
        (441.3196, 4.3, 7.18E-02, 1.09E+05, 2.51E+04, 4.5),
        (868.6699, 9.4, 7.67E-02, 1.07E+05, 2.85E+04, 3.9),
        (279.1589, 7.1, 6.79E-02, 1.04E+05, 3.05E+04, 3.5),
        (372.3466, 6.3, 6.92E-02, 1.04E+05, 3.28E+04, 3.3),
        (736.5927, 10.2, 7.34E-02, 1.02E+05, 2.27E+04, 4.7),
        (714.5349, 5.8, 6.61E-02, 9.98E+04, 4.38E+04, 2.4),
        (482.3668, 4.1, 6.47E-02, 9.98E+04, 2.33E+04, 4.4),
        (626.4832, 5.9, 6.34E-02, 9.65E+04, 3.28E+04, 3.0),
        (397.2942, 4.3, 5.66E-02, 8.70E+04, 1.95E+04, 4.6),
        (852.6762, 11.2, 6.32E-02, 8.70E+04, 2.11E+04, 4.3),
        (808.6521, 11.5, 6.16E-02, 8.54E+04, 1.90E+04, 4.6),
        (326.2165, 1.2, 5.46E-02, 8.40E+04, 2.36E+04, 3.7),
        (664.5359, 9.0, 6.05E-02, 8.40E+04, 1.83E+04, 4.7),
        (928.6925, 7.7, 5.45E-02, 8.19E+04, 3.43E+04, 2.5),
        (413.2658, 7.1, 5.13E-02, 8.00E+04, 3.18E+04, 2.5),
        (912.6982, 9.2, 5.77E-02, 7.93E+04, 2.57E+04, 3.2),
        (199.1691, 2.2, 5.20E-02, 7.73E+04, 3.92E+04, 2.1),
        (896.7036, 10.9, 5.46E-02, 7.45E+04, 1.97E+04, 4.0),
        (582.4569, 5.9, 4.54E-02, 6.99E+04, 2.23E+04, 3.2),
        (764.6255, 11.8, 4.90E-02, 6.78E+04, 1.14E+04, 6.2),
        (906.8847, 21.8, 2.14E-02, 6.76E+04, 1.81E+04, 3.8),
        (624.2354, 15.0, 7.23E-01, 6.65E+04, 3.01E+04, 2.2),
        (573.4013, 4.2, 4.02E-02, 6.12E+04, 1.71E+04, 3.7),
        (774.5565, 4.8, 4.03E-02, 6.09E+04, 2.74E+04, 2.3),
        (414.3207, 4.3, 3.72E-02, 5.80E+04, 1.35E+04, 4.3),
        (510.3985, 5.0, 3.72E-02, 5.71E+04, 1.54E+04, 3.8),
        (344.2272, 1.1, 3.74E-02, 5.71E+04, 2.51E+04, 2.4),
        (778.6310, 8.3, 3.69E-02, 5.67E+04, 1.51E+04, 3.8),
        (692.5676, 10.6, 3.96E-02, 5.48E+04, 1.23E+04, 4.6),
        (698.5413, 6.9, 3.49E-02, 5.32E+04, 1.72E+04, 3.2),
        (167.0335, 7.1, 3.36E-02, 5.28E+04, 1.46E+04, 3.6),
        (181.0497, 4.9, 3.22E-02, 5.13E+04, 1.66E+04, 3.1),
        (742.5663, 6.8, 3.35E-02, 5.04E+04, 1.93E+04, 2.8),
        (654.5139, 7.0, 3.27E-02, 4.97E+04, 1.48E+04, 3.5),
        (279.1595, 9.4, 3.02E-02, 4.20E+04, 1.62E+04, 2.7),
        (171.1379, 1.8, 2.57E-02, 4.19E+04, 1.85E+04, 2.2),
        (441.2973, 8.8, 3.08E-02, 4.10E+04, 9.95E+03, 4.4),
        (217.1805, 2.2, 2.37E-02, 3.43E+04, 1.42E+04, 2.6),
        (370.2939, 4.3, 2.03E-02, 3.14E+04, 7.94E+03, 4.0),
        (201.1124, 1.3, 1.65E-02, 2.63E+04, 1.05E+04, 2.5),
        (192.1379, 1.6, 1.36E-02, 2.18E+04, 1.06E+04, 2.0),
        # Page S41 (14 Pos rows)
        (221.1381, 1.2, 1.18E-02, 1.78E+04, 9.00E+03, 2.1),
        (310.2017, 4.9, 1.07E-02, 1.67E+04, 5.73E+03, 2.9),
        (293.1750, 4.9, 9.55E-03, 1.53E+04, 4.66E+03, 3.2),
        (171.1378, 2.1, 8.67E-03, 1.37E+04, 6.40E+03, 2.1),
        (305.1566, 1.1, 6.94E-03, 1.08E+04, 5.07E+03, 2.2),
        (315.1569, 4.9, 6.49E-03, 1.08E+04, 3.54E+03, 2.9),
        (803.5420, 7.1, 5.50E-03, 8.68E+03, 1.02E+03, 8.5),
        (273.1663, 1.2, 4.99E-03, 7.85E+03, 3.78E+03, 2.1),
        (167.0344, 9.5, 5.75E-03, 7.84E+03, 3.37E+03, 2.5),
        (255.1554, 1.8, 3.54E-03, 5.85E+03, 2.60E+03, 2.1),
        (607.3236, 4.8, 3.08E-03, 5.12E+03, 9.89E+02, 4.9),
        (413.2667, 9.5, 3.29E-03, 4.23E+03, 2.35E+03, 2.0),
        (408.3112, 9.5, 1.39E-03, 2.15E+03, 7.42E+02, 2.7),
        (731.6087, 19.3, 3.03E-04, 9.85E+02, 3.08E+02, 3.2),
    ]
    s1_neg = [
        # Page S41 (7 Neg rows)
        (793.4747, 4.2, 1.87E-01, 2.75E+04, 1.18E+04, 2.3),
        (561.4092, 17.5, 1.02E-02, 1.26E+04, 3.22E+03, 4.0),
        (563.4072, 17.6, 5.05E-03, 6.29E+03, 2.69E+03, 2.4),
        (487.2260, 7.6, 3.56E-02, 5.24E+03, 2.47E+03, 2.1),
        (564.3463, 8.8, 3.97E-03, 4.95E+03, 1.63E+03, 3.1),
        (605.3585, 17.7, 3.25E-03, 4.06E+03, 8.52E+02, 4.9),
        (607.3575, 17.7, 2.93E-03, 3.66E+03, 1.12E+03, 3.3),
    ]
    s2_pos = [
        # Page S42 (22 unique Pos rows; row 23 in PDF duplicates row 1 199.1684 @ 3.9)
        (199.1684, 3.9, 6.21E-01, 1.17E+06, 4.89E+05, 2.4),
        (287.2208, 3.9, 1.56E-01, 2.94E+05, 1.26E+05, 2.4),
        (177.0536, 1.6, 1.07E-01, 2.01E+05, 9.80E+04, 2.1),
        (181.0497, 4.9, 9.22E-02, 1.74E+05, 4.83E+04, 3.6),
        (199.1691, 2.2, 6.99E-02, 1.31E+05, 5.31E+04, 2.5),
        (624.2354, 15.0, 1.10E+00, 1.12E+05, 5.01E+04, 2.2),
        (217.1805, 2.2, 3.72E-02, 6.99E+04, 2.20E+04, 3.2),
        (310.2017, 4.9, 3.44E-02, 6.47E+04, 1.92E+04, 3.4),
        (304.2474, 3.9, 3.16E-02, 5.95E+04, 2.69E+04, 2.2),
        (192.1379, 1.6, 3.15E-02, 5.93E+04, 2.54E+04, 2.3),
        (293.1750, 4.9, 2.91E-02, 5.48E+04, 1.69E+04, 3.3),
        (201.1124, 1.3, 2.86E-02, 5.38E+04, 2.18E+04, 2.5),
        (315.1569, 4.9, 2.83E-02, 5.33E+04, 1.21E+04, 4.4),
        (607.3236, 4.8, 2.83E-02, 5.32E+04, 7.08E+03, 7.6),
        (309.2029, 3.9, 2.61E-02, 4.90E+04, 2.30E+04, 2.1),
        (171.1378, 2.1, 1.50E-02, 2.83E+04, 1.26E+04, 2.3),
        (744.1698, 14.5, 1.87E-01, 1.90E+04, 9.13E+03, 2.0),
        (245.0780, 1.6, 4.15E-03, 7.83E+03, 3.89E+03, 2.0),
        (602.3682, 4.9, 4.11E-03, 7.73E+03, 1.98E+03, 3.9),
        (408.3112, 9.5, 4.08E-03, 6.41E+03, 3.15E+03, 2.0),
        (899.4908, 4.9, 2.36E-03, 4.43E+03, 8.26E+02, 5.4),
        (803.5438, 9.5, 1.80E-03, 2.83E+03, 1.18E+03, 2.4),
    ]
    s3_pos = [
        # Page S43 (30 Pos rows)
        (158.1905, 1.2, 4.10E-01, 8.08E+05, 2.76E+05, 2.9),
        (279.1595, 9.4, 4.89E-01, 7.10E+05, 2.42E+05, 2.8),
        (171.1379, 1.8, 3.47E-01, 6.86E+05, 2.86E+05, 2.3),
        (251.1837, 1.2, 1.70E-01, 3.29E+05, 1.41E+05, 2.3),
        (173.0785, 1.1, 1.57E-01, 3.10E+05, 1.17E+05, 2.5),
        (698.2560, 16.4, 2.64E+00, 2.77E+05, 1.00E+05, 2.7),
        (233.1734, 1.8, 1.36E-01, 2.69E+05, 1.17E+05, 2.2),
        (408.3112, 9.5, 1.72E-01, 2.50E+05, 3.80E+04, 6.1),
        (391.2846, 9.5, 1.21E-01, 1.77E+05, 4.86E+04, 3.4),
        (172.2058, 1.3, 8.20E-02, 1.62E+05, 5.14E+04, 3.0),
        (193.1422, 1.2, 7.77E-02, 1.52E+05, 6.88E+04, 2.1),
        (803.5438, 9.5, 8.47E-02, 1.24E+05, 1.97E+04, 5.9),
        (167.0344, 9.5, 7.96E-02, 1.15E+05, 3.94E+04, 2.8),
        (194.1178, 1.0, 5.69E-02, 1.08E+05, 3.94E+04, 2.6),
        (247.2266, 3.7, 5.37E-02, 1.04E+05, 4.44E+04, 2.3),
        (261.1113, 1.1, 4.97E-02, 9.97E+04, 3.70E+04, 2.5),
        (785.2325, 15.9, 8.47E-01, 9.57E+04, 3.86E+04, 2.2),
        (744.1698, 14.5, 9.08E-01, 9.50E+04, 3.87E+04, 2.3),
        (293.1954, 1.4, 4.47E-02, 8.64E+04, 3.63E+04, 2.3),
        (235.1542, 1.3, 4.29E-02, 8.18E+04, 4.01E+04, 2.1),
        (277.2014, 1.8, 4.01E-02, 7.73E+04, 3.06E+04, 2.5),
        (255.1554, 1.8, 3.90E-02, 7.56E+04, 3.38E+04, 2.2),
        (201.0732, 1.1, 3.65E-02, 7.10E+04, 2.89E+04, 2.3),
        (215.1256, 1.2, 3.33E-02, 6.62E+04, 2.79E+04, 2.2),
        (413.2667, 9.5, 4.32E-02, 6.18E+04, 2.33E+04, 2.6),
        (203.0917, 1.3, 2.95E-02, 5.87E+04, 2.69E+04, 2.1),
        (277.1286, 1.3, 2.68E-02, 5.24E+04, 2.35E+04, 2.1),
        (223.1543, 1.1, 2.70E-02, 5.19E+04, 2.37E+04, 2.2),
        (261.2422, 4.3, 2.47E-02, 4.76E+04, 1.83E+04, 2.5),
        (273.1663, 1.2, 2.22E-02, 4.31E+04, 1.88E+04, 2.3),
    ]
    s3_neg = [
        # Page S43 (2 Neg rows)
        (199.1705, 3.7, 4.50E-02, 7.11E+03, 3.34E+03, 2.2),
        (277.1445, 1.9, 2.65E-02, 4.19E+03, 8.85E+02, 4.8),
    ]

    assert len(s1_pos) + len(s1_neg) == 100, f"S1 expected 100, got {len(s1_pos)+len(s1_neg)}"
    assert len(s2_pos) == 22, f"S2 expected 22, got {len(s2_pos)}"
    assert len(s3_pos) + len(s3_neg) == 32, f"S3 expected 32, got {len(s3_pos)+len(s3_neg)}"

    rows = []
    for table_id, solvent, pol, data in [
        ("Table_S1", "CHCl3", "Pos", s1_pos),
        ("Table_S1", "CHCl3", "Neg", s1_neg),
        ("Table_S2", "MeOH",  "Pos", s2_pos),
        ("Table_S3", "H2O",   "Pos", s3_pos),
        ("Table_S3", "H2O",   "Neg", s3_neg),
    ]:
        for mz, rt, std5, abs5, abs1, fc in data:
            rows.append({
                "source_table": table_id,
                "solvent": solvent,
                "polarity": pol,
                "mz": round(mz, 4),
                "rt_min": round(rt, 2),
                "avg_std_area_5mL": std5,
                "avg_abs_area_5mL": abs5,
                "avg_abs_area_1mL": abs1,
                "fold_change_5mL_vs_1mL": fc,
            })

    df = pd.DataFrame(rows)
    # Cross-check overlap with Paper 268 UBQ (15 ppm & +/-0.35 min)
    ubq = pd.read_csv(UBQ_CSV)
    ubq["pol"] = ubq["Ion adduct"].apply(lambda s: "Neg" if str(s).strip().endswith("-") else "Pos")
    overlaps = []
    for _, r in df.iterrows():
        u = ubq[ubq["pol"] == r["polarity"]]
        d_ppm = np.abs(u["m/z"].values - r["mz"]) / r["mz"] * 1e6
        d_rt = np.abs(u["Average TR (min)"].values - r["rt_min"])
        cand = np.where((d_ppm <= 15.0) & (d_rt <= 0.35))[0]
        if len(cand) > 0:
            overlaps.append(";".join(sorted(set(u.iloc[cand]["Contaminant ID"].tolist()))))
        else:
            overlaps.append("")
    df["overlaps_paper_ubq_id"] = overlaps

    out_p = os.path.join(OUT_DIR, "paper_solvent_contaminants_S1_S3.csv")
    df.to_csv(out_p, index=False)
    print(f"Saved {out_p}: {len(df)} total solvent rows (CHCl3={len(s1_pos)+len(s1_neg)}, MeOH={len(s2_pos)}, H2O={len(s3_pos)+len(s3_neg)}) | Pos={(df['polarity']=='Pos').sum()}, Neg={(df['polarity']=='Neg').sum()}")
    print(f"  Unique (pol, mz±15ppm, rt±0.3m) solvent ions approx: {len(df.assign(mk=df['mz'].round(2), rk=df['rt_min'].round(0)).drop_duplicates(['polarity','mk','rk']))}")
    ov = df[df["overlaps_paper_ubq_id"] != ""]
    print(f"  Overlaps with Paper 268 UBQ (15ppm & 0.35m): {len(ov)} rows")
    if len(ov):
        print(ov[["solvent", "polarity", "mz", "rt_min", "overlaps_paper_ubq_id"]].to_string(index=False))
    return df

def check_leaks(sdf, solv_df):
    print("\n=== DIAGNOSTIC LEAK CHECK AGAINST newly_discovered_{pos,neg}_ge3_platforms.csv ===")
    for pol, p_csv in [("Pos", NEW_POS_CSV), ("Neg", NEW_NEG_CSV)]:
        if not os.path.exists(p_csv):
            continue
        ndf = pd.read_csv(p_csv)
        mz_col = next((c for c in ["canonical_mz", "mz", "qehf_mz", "bruker_mz", "agilent_mz"] if c in ndf.columns), None)
        rt_col = next((c for c in ["canonical_rt_min", "rt_min", "qehf_rt_min", "bruker_rt_min", "agilent_rt_min"] if c in ndf.columns), None)
        if not mz_col or not rt_col:
            print(f"  {pol} cols={ndf.columns.tolist()[:10]}")
            continue
        nmz = ndf[mz_col].values.astype(float)
        nrt = ndf[rt_col].values.astype(float)

        # SPLASH hits
        s_sub = sdf[sdf["polarity"] == pol]
        splash_hits = []
        for _, sr in s_sub.iterrows():
            d_ppm = np.abs(nmz - sr["theoretical_mz"]) / sr["theoretical_mz"] * 1e6
            d_rt = np.abs(nrt - sr["avg_rt_dionex_min"])
            cand = np.where((d_ppm <= 15.0) & (d_rt <= 0.5))[0]
            for c in cand:
                splash_hits.append((c, sr["standard_name"], sr["adduct"], round(nmz[c], 4), round(nrt[c], 2), round(d_ppm[c], 1)))

        # Solvent hits
        v_sub = solv_df[solv_df["polarity"] == pol]
        solv_hit_idxs = set()
        for _, vr in v_sub.iterrows():
            d_ppm = np.abs(nmz - vr["mz"]) / vr["mz"] * 1e6
            d_rt = np.abs(nrt - vr["rt_min"])
            cand = np.where((d_ppm <= 15.0) & (d_rt <= 0.4))[0]
            solv_hit_idxs.update(cand.tolist())

        print(f"  {pol} newly_discovered ({len(ndf)}): SPLASH hits={len(set(x[0] for x in splash_hits))} ({len(splash_hits)} adduct matches), Solvent S1-S3 hits={len(solv_hit_idxs)}")
        for h in splash_hits[:10]:
            print("    SPLASH hit:", h)

def main():
    sdf = build_splash_table()
    solv_df = build_solvent_table()
    check_leaks(sdf, solv_df)

if __name__ == "__main__":
    main()
