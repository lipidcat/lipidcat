#!/usr/bin/env python3
"""
Lipid CAT v0.3.0 — Step 3B-1 Tier 3 Pipeline:
  1. Pre-Stage Cleanup Manifest (same-instrument |dRT|>0.40m bridges, prescreen metadata sync,
     tightened 59.0604-BP + sub-15% FMD/212-Da & BP_is_FMD demotions)
  2. Conservative Fisher/Axygen Co-Elution Adduct Grouping (Policy A3, <=0.10 min, 100% ID preservation)
  3. Continuous-Eluter Tagging (Policy A4, >=5 RT-split features <=5 ppm spanning >=5.0 min + MS2 check)
  4. Tier 3 Automated Formula (msbuddy 2.1.2 on 1,804 priority features) + Custom Si/PDMS & Polymer KMD
     (PEG +44.0262, PPG +58.0419, PP +42.0470, PDMS +74.0188, C2H4 +28.0313, CH2 +14.0157) +
     High-Purity Subformula Closure across all 6,434 unannotated primary MS2 features
  5. Exact-Mass Suspect Screening (<=5 ppm) against NORMAN SLE (S119 PLASTCHEM, S133 MPLEACH,
     S77 FCCDB, S47/S48/S49, S0 SusDat) AND LIPID MAPS LMSD (endogenous mimic safety guard)
  6. IDF-Weighted Modified Cosine + GNPS Top-K=10 Mutual + Louvain (res=1.2) Priority Hubs &
     Evidence Packets (for Step 3B-2 subagent manual elucidation)
  7. SIRIUS 6.6.4 Input Package (v030_priority_for_sirius.mgf, RDKit-validated
     plastchem_mpleach_fccdb_sirius.tsv, and verified run_sirius6_v030.ps1)

Strictly READ-ONLY on ref_db/, raw_data/, literature/, target_lists/, processed_data/others/.
All outputs are written exclusively to:
  processed_data\\exploration\\05_v030_annotation\\tier3_and_sirius\\
  processed_data\\exploration\\05_v030_annotation\\sirius\\
"""
import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))

import argparse
import bisect
import csv
import gzip
import hashlib
import json
import math
import os
import re
import sqlite3
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

# CRITICAL (Windows): Import onnxruntime BEFORE numpy/scipy/rdkit/numba to prevent
# lazy-load MSVC/OpenMP DLL access violation inside msbuddy 2.1.2's ONNX runtime!
try:
    import onnxruntime as _ort  # noqa: F401
except Exception:
    pass

import networkx as nx
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from scipy.sparse import csr_matrix

RDLogger.DisableLog("rdApp.*")

# =============================================================================
# PATHS & CONSTANTS
# =============================================================================
REPO_ROOT = Path(str(_REPO_ROOT))
DB_PATH = REPO_ROOT / "ref_db" / "lipid_cat_v0.2.0.sqlite"
OUT_BASE = REPO_ROOT / "processed_data" / "exploration" / "05_v030_annotation"
TIER3_DIR = OUT_BASE / "tier3_and_sirius"
SIRIUS_DIR = OUT_BASE / "sirius"
SUSPECTS_DIR = OUT_BASE / "suspects"
SIRIUS_TOOLS_DIR = REPO_ROOT / "processed_data" / "tools" / "sirius6"

# Exact atomic & adduct masses (IUPAC monoisotopic)
M_H = 1.00782503223
M_E = 0.000548579909
M_PROTON = M_H - M_E          # 1.00727645232
M_C = 12.0000000
M_N = 14.00307400443
M_O = 15.99491461957
M_NA = 22.9897692820
M_K = 38.9637064864
M_P = 30.97376199842
M_S = 31.9720711744
M_SI = 27.97692653465
M_CL = 34.968852682
M_NH4_ION = M_N + 4 * M_H - M_E        # 18.03382555
M_NA_ION = M_NA - M_E                  # 22.98922070
M_K_ION = M_K - M_E                    # 38.96315791
M_H2O = 2 * M_H + M_O                  # 18.01056468
M_FA = M_C + 2 * M_H + 2 * M_O         # 46.00547930
M_HCOONA = M_C + M_H + 2 * M_O + M_NA  # 67.98742355
M_SI_UNIT = 2 * M_C + 6 * M_H + M_O + M_SI  # 74.01879423 (Me2SiO)
M_ME3SI2O = 6 * M_C + 18 * M_H + M_O + 2 * M_SI  # 162.053240 (HMDSO, MD0M)

POS_ADDUCT_MASS = {
    "[M+H]+": M_PROTON,
    "[M+NH4]+": M_NH4_ION,
    "[M+Na]+": M_NA_ION,
    "[M+K]+": M_K_ION,
    "[M-H2O+H]+": M_PROTON - M_H2O,
}
NEG_ADDUCT_MASS = {
    "[M-H]-": -M_PROTON,
    "[M+FA-H]-": M_FA - M_PROTON,
    "[M+Cl]-": M_CL + M_E,
    "[M+Na-2H]-": M_NA - 2 * M_H + M_E,
}

# Organosiloxane / PDMS formula templates (n = 2..24)
def build_pdms_templates():
    """Precompute exact m/z templates for Cyclic Dn, Linear silanol Ln, Methyl-capped MDnM."""
    templates = []
    # Cyclic Dn: (C2H6OSi)n, n=4..24
    for n in range(4, 25):
        neutral = n * M_SI_UNIT
        form = f"C{2*n}H{6*n}O{n}Si{n}"
        for add_name, add_m in [("[M+H]+", M_PROTON), ("[M+NH4]+", M_NH4_ION), ("[M+Na]+", M_NA_ION)]:
            templates.append((neutral + add_m, f"Cyclic_PDMS_D{n}", form, add_name, neutral, n))
    # Linear silanol Ln: HO-(C2H6OSi)n-H = (C2H6OSi)n + H2O, n=4..24
    for n in range(4, 25):
        neutral = n * M_SI_UNIT + M_H2O
        form = f"C{2*n}H{6*n+2}O{n+1}Si{n}"
        for add_name, add_m in [("[M+H]+", M_PROTON), ("[M+NH4]+", M_NH4_ION), ("[M+Na]+", M_NA_ION)]:
            templates.append((neutral + add_m, f"Linear_PDMS_L{n}", form, add_name, neutral, n))
    # Methyl-capped MDnM: Me3SiO-(Me2SiO)n-SiMe3 = HMDSO + n*(Me2SiO), n=2..22
    for n in range(2, 23):
        neutral = M_ME3SI2O + n * M_SI_UNIT
        form = f"C{2*n+6}H{6*n+18}O{n+1}Si{n+2}"
        for add_name, add_m in [("[M+H]+", M_PROTON), ("[M+NH4]+", M_NH4_ION), ("[M+Na]+", M_NA_ION)]:
            templates.append((neutral + add_m, f"MeCapped_PDMS_MD{n}M", form, add_name, neutral, n))
    templates.sort(key=lambda x: x[0])
    return templates

PDMS_TEMPLATES = build_pdms_templates()
PDMS_TEMPLATE_MZS = [t[0] for t in PDMS_TEMPLATES]


# =============================================================================
# SHARED HELPERS
# =============================================================================
def open_ro_db():
    return sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)


def is_struct_annotated(row):
    name = (row["structural_name"] or "").strip()
    lvl = (row["annotation_level"] or "").strip()
    if lvl == "Unannotated_Paper_Discrepancy" or name.startswith("Unconfirmed"):
        return False
    return name != ""


def load_v020_data():
    """Load features, compounds, primary_ms2_features, and spectra from v0.2.0 SQLite."""
    con = open_ro_db()
    con.row_factory = sqlite3.Row

    all_feats = [dict(r) for r in con.execute("""
        SELECT f.*, c.structural_name, c.formula, c.smiles, c.inchikey,
               c.chemical_class, c.annotation_level, c.keller2008_putative_note,
               c.homologue_series_id, c.homologue_step_name
        FROM features f
        JOIN compounds c ON f.compound_id = c.compound_id
    """)]
    feat_by_id = {f["feature_id"]: f for f in all_feats}

    pms2_ids = {r[0] for r in con.execute("SELECT feature_id FROM primary_ms2_features")}
    pms2 = [feat_by_id[fid] for fid in pms2_ids]
    pms2_unann = [f for f in pms2 if not is_struct_annotated(f)]
    prio_union = [f for f in pms2 if f["is_cross_container"] == 1 or f["quality_grade"] == "A"]
    prio_unann = [f for f in prio_union if not is_struct_annotated(f)]

    # Load container evidence for blank_fc / n_replicates
    fce_by_f = defaultdict(dict)
    for r in con.execute("SELECT * FROM feature_container_evidence"):
        fce_by_f[r["feature_id"]][r["container"]] = dict(r)

    # Load spectra
    all_specs = []
    specs_by_f = defaultdict(list)
    usable_specs_by_f = defaultdict(list)
    for r in con.execute("SELECT * FROM spectra"):
        d = dict(r)
        pks = json.loads(d["peaks_json"] or "[]")
        if pks:
            mx = max(p[1] for p in pks)
            if mx > 0:
                pks = [(float(p[0]), 100.0 * float(p[1]) / mx) for p in pks]
        d["peaks"] = pks
        all_specs.append(d)
        specs_by_f[d["feature_id"]].append(d)
        # Keep non-C_LowSignal spectra (including conflicted spectra as fallback only);
        # best_purity_spec() strictly ranks non-conflicted spectra ahead of conflicted ones.
        if d["quality_tier"] != "C_LowSignal":
            usable_specs_by_f[d["feature_id"]].append(d)

    con.close()
    return {
        "all_feats": all_feats,
        "feat_by_id": feat_by_id,
        "pms2": pms2,
        "pms2_unann": pms2_unann,
        "prio_union": prio_union,
        "prio_unann": prio_unann,
        "fce_by_f": fce_by_f,
        "all_specs": all_specs,
        "specs_by_f": specs_by_f,
        "usable_specs_by_f": usable_specs_by_f,
    }


def best_purity_spec(spec_list):
    """Select the highest-purity usable spectrum for formula elucidation.

    Strictly prefers non-conflicted spectra (ms2_conflict_flag == 0) ahead of
    conflicted spectra, and uses is_primary_representative == 1 as a tiebreaker
    so a conflicted high-purity low-CE scan cannot displace a clean primary
    representative (e.g. during Policy A4 continuous_bleed cosine checks).
    """
    if not spec_list:
        return None
    tier_rank = {
        "A_High": 0,
        "B5_SinglePlat_Gt1000Da": 1,
        "B4_OffRT": 2,
        "B2_LowFrag": 3,
        "B3_UnverifiedPurity_2023CSV": 4,
        "B1_Chimeric": 5,
        "C_LowSignal": 6,
    }
    def key(s):
        is_conf = 1 if bool(s.get("ms2_conflict_flag")) else 0
        tr = tier_rank.get(s["quality_tier"], 9)
        is_orb = 0 if "Orbitrap" in (s["analyzer_type"] or "") else 1
        pur = float(s["precursor_purity"]) if s["precursor_purity"] is not None else 0.50
        # Prefer non-conflicted, high-purity (>=0.85 / >=0.70) A_High Orbitrap with rich non-prec fragments
        pur_bucket = 0 if pur >= 0.85 else (1 if pur >= 0.70 else 2)
        is_not_prim = 0 if bool(s.get("is_primary_representative")) else 1
        ce = s["collision_energy"] or ""
        is_med_hi = 0 if ("40" in ce or "35" in ce) else 1
        np5 = int(s["n_non_prec_gt5pct"] or 0)
        return (is_conf, tr, is_orb, pur_bucket, -(1 if np5 >= 3 else 0), is_not_prim, -round(pur, 2), is_med_hi, -np5, -(s["ms2_snr"] or 0.0))
    return sorted(spec_list, key=key)[0]


def prep_vec(pks, pmz, remove_prec=True, min_mz=50.0):
    """Sqrt-weighted L2-normalized spectrum vector."""
    filt = [
        (m, math.sqrt(i))
        for m, i in pks
        if i >= 1.0 and m >= min_mz and (not remove_prec or abs(m - pmz) > 0.5)
    ]
    if not filt:
        filt = [(m, math.sqrt(i)) for m, i in pks if i >= 1.0 and m >= min_mz]
    filt.sort()
    merged = []
    for m, w in filt:
        if merged and abs(m - merged[-1][0]) <= 0.015:
            if w > merged[-1][1]:
                merged[-1] = (m, math.hypot(merged[-1][1], w))
            else:
                merged[-1] = (merged[-1][0], math.hypot(merged[-1][1], w))
        else:
            merged.append((m, w))
    norm = math.sqrt(sum(w * w for _, w in merged))
    if norm <= 0:
        return []
    return [(m, w / norm) for m, w in merged]


def exact_cos(v1, v2, tol=0.02):
    i = j = 0
    n1, n2 = len(v1), len(v2)
    score = 0.0
    matched = 0
    while i < n1 and j < n2:
        d = v1[i][0] - v2[j][0]
        if abs(d) <= tol:
            score += v1[i][1] * v2[j][1]
            matched += 1
            i += 1
            j += 1
        elif d < 0:
            i += 1
        else:
            j += 1
    return score, matched


def mod_cos(v1, pmz1, v2, pmz2, tol=0.02):
    dm = pmz1 - pmz2
    cand = []
    i = j = 0
    n1, n2 = len(v1), len(v2)
    while i < n1 and j < n2:
        d = v1[i][0] - v2[j][0]
        if abs(d) <= tol:
            cand.append((v1[i][1] * v2[j][1], i, j))
            i += 1
            j += 1
        elif d < 0:
            i += 1
        else:
            j += 1
    if abs(dm) > tol:
        i = j = 0
        while i < n1 and j < n2:
            d = (v1[i][0] - dm) - v2[j][0]
            if abs(d) <= tol:
                cand.append((v1[i][1] * v2[j][1], i, j))
                i += 1
                j += 1
            elif d < 0:
                i += 1
            else:
                j += 1
    if not cand:
        return 0.0, 0
    cand.sort(reverse=True)
    u1, u2 = set(), set()
    score = 0.0
    matched = 0
    for w, a, b in cand:
        if a not in u1 and b not in u2:
            u1.add(a)
            u2.add(b)
            score += w
            matched += 1
    return score, matched


def sha256_file(path: Path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# =============================================================================
# PHASE 1: PRE-STAGE CLEANUP MANIFEST
# =============================================================================
def run_prestage_phase(data):
    print("\n=== PHASE 1: PRE-STAGE CLEANUP MANIFEST ===")
    feat_by_id = data["feat_by_id"]
    all_specs = data["all_specs"]

    # 1A. Pairwise same-instrument/same-container A_High |obs_rt_i - obs_rt_j| > 0.40 min
    ahigh_by_fic = defaultdict(list)
    for s in all_specs:
        if s["quality_tier"] == "A_High" and s["obs_rt_min"] is not None:
            for c in (s["containers_list"] or "").split(";"):
                if c:
                    ahigh_by_fic[(s["feature_id"], s["instrument"], c)].append(s)

    drt_issues = []
    seen_fi = set()
    for (fid, inst, cont), sl in sorted(ahigh_by_fic.items()):
        if len(sl) < 2 or (fid, inst) in seen_fi:
            continue
        rts = [float(s["obs_rt_min"]) for s in sl]
        span = max(rts) - min(rts)
        if span > 0.40:
            seen_fi.add((fid, inst))
            f = feat_by_id[fid]
            sl_sorted = sorted(sl, key=lambda x: float(x["obs_rt_min"]))
            s_lo, s_hi = sl_sorted[0], sl_sorted[-1]
            v1 = prep_vec(s_lo["peaks"], s_lo["precursor_mz"], True, 50.0)
            v2 = prep_vec(s_hi["peaks"], s_hi["precursor_mz"], True, 50.0)
            c50, m50 = exact_cos(v1, v2, 0.02)
            v1_85 = prep_vec(s_lo["peaks"], s_lo["precursor_mz"], True, 85.0)
            v2_85 = prep_vec(s_hi["peaks"], s_hi["precursor_mz"], True, 85.0)
            c85, m85 = exact_cos(v1_85, v2_85, 0.02)

            canon_rt = float(f["canonical_rt_dionex_min"])
            farther = s_lo if abs(float(s_lo["dionex_rt_min"]) - canon_rt) > abs(float(s_hi["dionex_rt_min"]) - canon_rt) else s_hi

            # Check if farther spectrum has QE HF 212 Da ringing + low clean fragments
            far_top = sorted(farther["peaks"], key=lambda x: -x[1])[:5]
            has_212 = any(211.5 <= m <= 213.5 and i >= 10.0 for m, i in far_top)

            if fid == "LCAT_MC_POS_0010":
                action = "SPLIT_FEATURE"
                spec_detail = {
                    "keep_with_parent_LCAT_MC_POS_0010": {
                        "spectrum_id": s_hi["spectrum_id"],
                        "obs_rt_min": s_hi["obs_rt_min"],
                        "ce": s_hi["collision_energy"],
                        "reason": "Closest to Corning G0018 (3.470m, +0.121m) and shares 255.175 with Corning CID20 255.170",
                    },
                    "split_to_new_feature": {
                        "new_feature_placeholder": "LCAT_MC_POS_0010_SPLIT_3p09m",
                        "spectrum_id": s_lo["spectrum_id"],
                        "obs_rt_min": s_lo["obs_rt_min"],
                        "ce": s_lo["collision_energy"],
                        "reason": "Distinct isomer 0.505m earlier (107.049/81.070/121.029, cos50=0.0 vs 3.591m); bridged only via Corning 3.470m",
                    },
                }
            elif fid == "LCAT_E_POS_0491":
                action = "DEMOTE_FARTHER_TO_B4_OffRT_AND_AUDIT_IDENTITY"
                spec_detail = {
                    "keep_in_core": s_lo["spectrum_id"],
                    "demote_to_B4_OffRT": farther["spectrum_id"],
                    "reason": "6.719m sHCD40 matches Exploris 6.525m (xcos=0.908); 7.166m sHCD20 is +0.280m off canon_rt (0.447m span) with 282->264 (-H2O, not Oleamide -NH3); audit whole feature vs true Oleamide LCAT_E_POS_0290 @ 5.712m",
                }
            else:
                action = "DEMOTE_FARTHER_SHCD20_TO_B4_OffRT"
                spec_detail = {
                    "demote_to_B4_OffRT": farther["spectrum_id"],
                    "has_qehf_212_ringing": has_212,
                    "reason": f"Same-instrument span {span:.3f}m > 0.40m; farther spectrum ({farther['collision_energy']} @ {farther['obs_rt_min']:.3f}m) demoted to B4_OffRT",
                }

            drt_issues.append({
                "feature_id": fid,
                "canonical_mz": f["canonical_mz"],
                "canonical_rt_dionex_min": canon_rt,
                "instrument": inst,
                "container": cont,
                "rt_span_min": round(span, 3),
                "cross_ce_cos50": round(c50, 4),
                "cross_ce_cos85": round(c85, 4),
                "spectra": [
                    {
                        "spectrum_id": x["spectrum_id"],
                        "collision_energy": x["collision_energy"],
                        "obs_rt_min": x["obs_rt_min"],
                        "dionex_rt_min": x["dionex_rt_min"],
                        "ms2_snr": x["ms2_snr"],
                    }
                    for x in sl_sorted
                ],
                "v030_action": action,
                "detail": spec_detail,
            })

    # 1B. Prescreen metadata-sync drift (structural_name set while annotation_level == 'Unannotated')
    meta_drift = []
    for f in data["pms2"]:
        name = (f["structural_name"] or "").strip()
        lvl = (f["annotation_level"] or "").strip()
        if name and lvl == "Unannotated":
            meta_drift.append({
                "feature_id": f["feature_id"],
                "compound_id": f["compound_id"],
                "canonical_mz": f["canonical_mz"],
                "canonical_rt_dionex_min": f["canonical_rt_dionex_min"],
                "current_structural_name": name,
                "current_annotation_level": lvl,
                "current_chemical_class": f["chemical_class"],
                "root_cause": "pipeline/build_db/build_v0_2_0.py:1827-1839 set c_obj['structural_name'] on merged compound without updating annotation_level/chemical_class",
                "v030_fix": (
                    "Re-verify against Oleamide/Elaidamide standards & SIRIUS/Tier2 (elutes +1.174m after confirmed Oleamide LCAT_E_POS_0290 @ 5.712m) and sync annotation_level+chemical_class"
                    if f["feature_id"] == "LCAT_E_POS_0491"
                    else "Sync annotation_level and chemical_class on merged prescreen compound"
                ),
            })

    # 1C. Tightened 59.0604-BP (ACN+NH4+) + sub-15% FMD/212-Da artifact demotions
    # Strict +-0.006 Da around 59.0604 prevents touching 59.0491 PPG (C3H7O+, e.g. LCAT_MC_SPEC_01375)!
    # Require BOTH (<2 clean non-FMD/non-212 peaks >=5%) AND (max_clean_peak < 15.0% OR Agilent 58.7/59.02 Q-TOF ringing)
    bp59_demotions = []
    bp59_protected_real = []
    for s in all_specs:
        if s["quality_tier"] != "A_High" or s["polarity"] != "Pos":
            continue
        pks = s["peaks"]
        if not pks:
            continue
        pks_s = sorted(pks, key=lambda x: -x[1])
        bp_m, _ = pks_s[0]
        if abs(bp_m - 59.0604) > 0.006:
            continue
        pmz = float(s["precursor_mz"])
        in_iso = lambda m: (-0.5 <= (m - pmz) <= 2.5)
        other5 = [
            (m, i) for m, i in pks_s[1:]
            if (not in_iso(m)) and abs(m - 59.0604) > 0.02 and abs(m - 60.0638) > 0.02 and i >= 5.0
        ]
        def is_artifact_peak(m, inst):
            frac = m - math.floor(m)
            if m < 300.0 and 0.35 <= frac <= 0.88:
                return True
            if 211.5 <= m <= 213.0 and "QExactive" in (inst or ""):
                return True
            if "Agilent" in (inst or "") and (56.5 <= m <= 59.15) and abs(m - 59.0491) > 0.01:
                return True
            return False

        clean5 = [(m, i) for m, i in other5 if not is_artifact_peak(m, s["instrument"])]
        max_clean = clean5[0][1] if clean5 else 0.0
        if len(clean5) < 2 and max_clean < 15.0:
            bp59_demotions.append({
                "spectrum_id": s["spectrum_id"],
                "feature_id": s["feature_id"],
                "instrument": s["instrument"],
                "collision_energy": s["collision_energy"],
                "precursor_mz": pmz,
                "bp_mz": round(bp_m, 4),
                "n_clean_non_artifact_gt5pct": len(clean5),
                "max_clean_int": round(max_clean, 2),
                "top5_other_gt5pct": [[round(m, 4), round(i, 2)] for m, i in other5[:5]],
                "v030_target_tier": "C_LowSignal" if len(clean5) == 0 else "B2_LowFrag",
            })
        elif len(clean5) < 2 and max_clean >= 15.0:
            bp59_protected_real.append({
                "spectrum_id": s["spectrum_id"],
                "feature_id": s["feature_id"],
                "instrument": s["instrument"],
                "max_clean_peak": [round(clean5[0][0], 4), round(clean5[0][1], 2)],
                "reason": "Retained: genuine >=15% chemical fragment alongside 59.0604 (e.g. 119.086 cumyl or -ACN-NH4)",
            })

    # 1D. BP_is_FMD check (base peak itself has physically impossible mass defect for z=1, m<300, 0.42<=frac<=0.88)
    bp_fmd_demotions = []
    for s in all_specs:
        if s["quality_tier"] != "A_High":
            continue
        pks = s["peaks"]
        if not pks:
            continue
        pks_s = sorted(pks, key=lambda x: -x[1])
        bp_m, _ = pks_s[0]
        pmz = float(s["precursor_mz"])
        frac = bp_m - math.floor(bp_m)
        if bp_m < 300.0 and 0.42 <= frac <= 0.88 and abs(bp_m - pmz) > 0.5:
            # Exclude potential doubly charged ions where precursor itself has fractional mass 0.55..0.85
            pfrac = pmz - math.floor(pmz)
            is_maybe_z2 = (0.50 <= pfrac <= 0.85 and pmz < 300.0)
            bp_fmd_demotions.append({
                "spectrum_id": s["spectrum_id"],
                "feature_id": s["feature_id"],
                "instrument": s["instrument"],
                "collision_energy": s["collision_energy"],
                "precursor_mz": pmz,
                "bp_mz": round(bp_m, 4),
                "ms2_snr": s["ms2_snr"],
                "max_ms2_bp": s["max_ms2_bp"],
                "is_maybe_z2_review": is_maybe_z2,
                "top5": [[round(m, 4), round(i, 1)] for m, i in pks_s[:5]],
                "v030_target_tier": "REVIEW_Z2" if is_maybe_z2 else "C_LowSignal",
            })

    manifest = {
        "generated_from": str(DB_PATH),
        "code_fix_locations": {
            "same_inst_drt_guard": [
                "pipeline/build_db/build_v0_2_0.py:1503-1511 (enforce |obs_rt_i - obs_rt_j| <= 0.40m when grouping linked QE HF sHCD20/40)",
                "pipeline/build_db/build_v0_2_0.py:1962-1965 (enforce pairwise same-instrument/container |obs_rt| <= 0.40m on merged features; split if cos<0.30 else demote farther to B4_OffRT)",
            ],
            "prescreen_metadata_sync": "pipeline/build_db/build_v0_2_0.py:1827-1839 (sync annotation_level + chemical_class when prescreen updates structural_name on merged compound)",
            "bp59_and_fmd_qc": "pipeline/build_db/build_v0_2_0.py:260-266 (tighten 59.0604 +-0.006 Da window; evaluate FMD + QE HF 211.5-213.0 ringing down to >=5% when BP==59.0604; add BP_is_FMD guard for m<300 & 0.42<=frac<=0.88)",
        },
        "counts": {
            "same_instrument_drt_gt040_features": len(drt_issues),
            "prescreen_metadata_drift_features": len(meta_drift),
            "bp59_fmd_212_demotions": len(bp59_demotions),
            "bp59_protected_real_chemistry": len(bp59_protected_real),
            "bp_is_fmd_demotions": sum(1 for x in bp_fmd_demotions if not x["is_maybe_z2_review"]),
            "bp_is_fmd_z2_review": sum(1 for x in bp_fmd_demotions if x["is_maybe_z2_review"]),
        },
        "same_instrument_drt_gt040": drt_issues,
        "prescreen_metadata_sync": meta_drift,
        "bp59_fmd_212_demotions": bp59_demotions,
        "bp59_protected_real_chemistry": bp59_protected_real,
        "bp_is_fmd_demotions": bp_fmd_demotions,
    }

    out_path = TIER3_DIR / "prestage_cleanup_manifest.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)
    print(f"  Wrote {out_path}")
    print(f"  Counts: {manifest['counts']}")
    return manifest


# =============================================================================
# PHASE 2: CONSERVATIVE CO-ELUTION ADDUCT GROUPING (POLICY A3)
# =============================================================================
def run_adduct_grouping_phase(data):
    print("\n=== PHASE 2: CONSERVATIVE FISHER/AXYGEN CO-ELUTION ADDUCT GROUPING (<=0.10 min) ===")
    all_feats = data["all_feats"]
    feat_by_id = data["feat_by_id"]
    usable_specs_by_f = data["usable_specs_by_f"]
    fce_by_f = data["fce_by_f"]

    # Precompute best-spectrum vectors for MS2 corroboration
    vec_by_f = {}
    for fid, sl in usable_specs_by_f.items():
        bs = best_purity_spec(sl)
        if bs:
            vec_by_f[fid] = (bs["precursor_mz"], prep_vec(bs["peaks"], bs["precursor_mz"], True, 50.0), bs["peaks"])

    def pair_ms2_support(fid1, fid2):
        if fid1 not in vec_by_f or fid2 not in vec_by_f:
            return None, None, 0
        pmz1, v1, p1 = vec_by_f[fid1]
        pmz2, v2, p2 = vec_by_f[fid2]
        ec, em = exact_cos(v1, v2, 0.02)
        mc, mm = mod_cos(v1, pmz1, v2, pmz2, 0.02)
        # Also check if lower precursor appears as a >=3% fragment in higher precursor's MS2 (e.g. [M+NH4]+ -> [M+H]+)
        hi_p, lo_m = (p2, pmz1) if pmz2 > pmz1 else (p1, pmz2)
        prec_in_ms2 = any(abs(m - lo_m) <= 0.015 and i >= 3.0 for m, i in hi_p)
        return max(ec, mc), ec, (max(em, mm) + (2 if prec_in_ms2 else 0))

    # Build strict candidate neutral-mass stars per polarity
    # Allowed adduct forms per polarity:
    POS_FORMS = [
        ("[M+H]+", 1, M_PROTON),
        ("[M+NH4]+", 1, M_NH4_ION),
        ("[M+Na]+", 1, M_NA_ION),
        ("[M+K]+", 1, M_K_ION),
        ("[2M+H]+", 2, M_PROTON),
        ("[2M+NH4]+", 2, M_NH4_ION),
        ("[2M+Na]+", 2, M_NA_ION),
    ]
    NEG_FORMS = [
        ("[M-H]-", 1, -M_PROTON),
        ("[M+FA-H]-", 1, M_FA - M_PROTON),
        ("[M+Cl]-", 1, M_CL + M_E),
        ("[M+Na-2H]-", 1, M_NA - 2 * M_H + M_E),
    ]

    # Pairwise valid deltas (lo_adduct, hi_adduct, delta_mass) for direct pair seeding
    POS_PAIR_RULES = [
        ("[M+H]+", "[M+NH4]+", M_NH4_ION - M_PROTON, "NH4_vs_H", True),     # +17.02655 (MS2 usually shared)
        ("[M+H]+", "[M+Na]+", M_NA_ION - M_PROTON, "Na_vs_H", False),        # +21.98194
        ("[M+NH4]+", "[M+Na]+", M_NA_ION - M_NH4_ION, "Na_vs_NH4", False),   # +4.95539
        ("[M+H]+", "[M+K]+", M_K_ION - M_PROTON, "K_vs_H", False),           # +37.95588
        ("[M+Na]+", "[M+K]+", M_K_ION - M_NA_ION, "K_vs_Na", False),         # +15.97394
    ]
    NEG_PAIR_RULES = [
        ("[M-H]-", "[M+FA-H]-", M_FA, "FA_vs_H", True),                      # +46.00548
        ("[M-H]-", "[M+Cl]-", M_CL + M_H, "Cl_vs_H", False),                 # +35.97668
        ("[M-H]-", "[M+Na-2H]-", M_NA - M_H, "Na_vs_H", False),              # +21.98194
    ]

    def mz_tol(m):
        # Conservative Orbitrap/Q-TOF adduct tolerance: <= 5 ppm (floor 1.5 mDa, cap 3.5 mDa)
        return min(0.0035, max(0.0015, m * 5e-6))

    # Index features by polarity sorted by RT
    by_pol = defaultdict(list)
    for f in all_feats:
        if f["canonical_rt_dionex_min"] is not None:
            by_pol[f["polarity"]].append(f)

    # First flag likely 13C M+1 isotope features so we never anchor a fake adduct on a 13C peak
    is_13c_minor = set()
    for pol, flist in by_pol.items():
        flist.sort(key=lambda x: x["canonical_rt_dionex_min"])
        rts = [x["canonical_rt_dionex_min"] for x in flist]
        for i, fi in enumerate(flist):
            lo = bisect.bisect_left(rts, fi["canonical_rt_dionex_min"] - 0.06)
            hi = bisect.bisect_right(rts, fi["canonical_rt_dionex_min"] + 0.06)
            ci = set((fi["containers_list"] or "").split(";"))
            for j in range(lo, hi):
                if i == j:
                    continue
                fj = flist[j]
                dm = fi["canonical_mz"] - fj["canonical_mz"]
                if abs(dm - 1.003355) <= 0.003:
                    cj = set((fj["containers_list"] or "").split(";"))
                    if ci & cj:
                        # Only mark fi as 13C minor if fj has higher grade or no worse evidence
                        if (fj["quality_grade"] <= fi["quality_grade"]):
                            is_13c_minor.add(fi["feature_id"])
                            break

    # Generate candidate neutral-mass stars per polarity
    candidate_stars = []
    for pol, flist in by_pol.items():
        flist.sort(key=lambda x: x["canonical_rt_dionex_min"])
        rts = [x["canonical_rt_dionex_min"] for x in flist]
        pair_rules = POS_PAIR_RULES if pol == "Pos" else NEG_PAIR_RULES
        forms = POS_FORMS if pol == "Pos" else NEG_FORMS

        # Collect seed neutral masses (M, rt_center, container_set) from valid tight pairs (<=0.10m)
        seen_seeds = set()
        for i, fi in enumerate(flist):
            fid_i = fi["feature_id"]
            if fid_i in is_13c_minor:
                continue
            rti = fi["canonical_rt_dionex_min"]
            mzi = fi["canonical_mz"]
            ci = set(x for x in (fi["containers_list"] or "").split(";") if x)
            # Only group if at least one feature in the pair is Fisher or Axygen (Policy A3)
            # (we still allow linking to an Eppendorf LCAT_E_CMP_* anchor without ever merging two LCAT_E_CMP_*!)
            lo = bisect.bisect_left(rts, rti - 0.10)
            hi = bisect.bisect_right(rts, rti + 0.10)

            for j in range(lo, hi):
                if j <= i:
                    continue
                fj = flist[j]
                fid_j = fj["feature_id"]
                if fid_j in is_13c_minor:
                    continue
                cj = set(x for x in (fj["containers_list"] or "").split(";") if x)
                shared_c = ci & cj
                if not shared_c:
                    continue
                # Must involve at least one Fisher or Axygen feature
                if not (("Fisher" in shared_c) or ("Axygen" in shared_c)):
                    continue
                # Never merge two distinct legacy v0.1.3 LCAT_E_CMP_* compounds
                cmp_i, cmp_j = fi["compound_id"], fj["compound_id"]
                if cmp_i.startswith("LCAT_E_CMP_") and cmp_j.startswith("LCAT_E_CMP_") and cmp_i != cmp_j:
                    continue

                mzj = fj["canonical_mz"]
                rtj = fj["canonical_rt_dionex_min"]
                drt = abs(rtj - rti)
                f_lo, f_hi = (fi, fj) if mzi < mzj else (fj, fi)
                dm = f_hi["canonical_mz"] - f_lo["canonical_mz"]
                tol = mz_tol(f_hi["canonical_mz"])

                # Check monomer adduct pair rules
                matched_M = []
                for ad_lo, ad_hi, d_exp, rname, ms2_shared_expected in pair_rules:
                    if abs(dm - d_exp) <= tol:
                        # Infer neutral mass M
                        add_lo_val = POS_ADDUCT_MASS[ad_lo] if pol == "Pos" else NEG_ADDUCT_MASS[ad_lo]
                        add_hi_val = POS_ADDUCT_MASS[ad_hi] if pol == "Pos" else NEG_ADDUCT_MASS[ad_hi]
                        M_est = 0.5 * ((f_lo["canonical_mz"] - add_lo_val) + (f_hi["canonical_mz"] - add_hi_val))
                        if M_est >= 80.0:
                            matched_M.append((M_est, rname, ms2_shared_expected, drt))

                # Check Pos dimer rules ([M+H]+ with [2M+H]+/[2M+NH4]+/[2M+Na]+)
                if pol == "Pos" and f_hi["canonical_mz"] > 1.7 * f_lo["canonical_mz"]:
                    M_from_H = f_lo["canonical_mz"] - M_PROTON
                    if M_from_H >= 100.0:
                        for d_name, d_add, expect_ms2 in [
                            ("dimer_2M+H", M_PROTON, True),
                            ("dimer_2M+NH4", M_NH4_ION, True),
                            ("dimer_2M+Na", M_NA_ION, False),
                        ]:
                            if abs(f_hi["canonical_mz"] - (2 * M_from_H + d_add)) <= min(0.008, max(0.004, f_hi["canonical_mz"] * 10e-6)):
                                matched_M.append((M_from_H, d_name, expect_ms2, drt))

                for M_est, rname, ms2_exp, drt_p in matched_M:
                    # MS2 / tight-RT sanity check on the seed pair
                    best_c, ex_c, n_sh = pair_ms2_support(f_lo["feature_id"], f_hi["feature_id"])
                    if best_c is not None:
                        # Both have MS2!
                        if ms2_exp:
                            # For [M+H]/[M+NH4], [M-H]/[M+FA-H], [2M+H]/[M+H]: require MS2 support OR ultra-tight RT<=0.04m
                            if best_c < 0.30 and n_sh < 2 and drt_p > 0.04:
                                continue
                        else:
                            # For [M+Na]/[M+K] where MS2 often differs: require tight RT<=0.06m OR MS2 support>=0.25
                            if best_c < 0.25 and n_sh < 1 and drt_p > 0.06:
                                continue
                    else:
                        # At least one is MS1-only: require tight RT <= 0.08m
                        if drt_p > 0.08:
                            continue

                    seed_key = (pol, round(M_est, 2), round(0.5 * (rti + rtj), 1))
                    if seed_key in seen_seeds:
                        continue
                    seen_seeds.add(seed_key)

                    # Expand full neutral-mass star around (M_est, rt_center) within +-0.10m
                    rt_c = 0.5 * (rti + rtj)
                    slo = bisect.bisect_left(rts, rt_c - 0.10)
                    shi = bisect.bisect_right(rts, rt_c + 0.10)
                    members = {}  # adduct_name -> (best_feature, dm_ppm, drt)
                    for k in range(slo, shi):
                        fk = flist[k]
                        fk_id = fk["feature_id"]
                        if fk_id in is_13c_minor:
                            continue
                        ck = set(x for x in (fk["containers_list"] or "").split(";") if x)
                        if not (ck & shared_c):
                            continue
                        mzk = fk["canonical_mz"]
                        rtk = fk["canonical_rt_dionex_min"]
                        for ad_name, mult, add_m in forms:
                            pred_mz = mult * M_est + add_m
                            t_k = min(0.0035, max(0.0015, pred_mz * 5e-6))
                            if abs(mzk - pred_mz) <= t_k:
                                ppm_k = (mzk - pred_mz) / pred_mz * 1e6
                                drt_k = abs(rtk - rt_c)
                                prev = members.get(ad_name)
                                # Prefer primary MS2 feature, then tighter RT & ppm
                                sc = (0 if fk["quality_grade"] != "D" else 1, drt_k, abs(ppm_k))
                                if prev is None or sc < prev[3]:
                                    members[ad_name] = (fk, ppm_k, drt_k, sc)
                                break
                    if len(members) >= 2:
                        # Check distinct feature IDs and no merging of >=2 distinct LCAT_E_CMP_*
                        f_objs = [v[0] for v in members.values()]
                        e_cmps = {x["compound_id"] for x in f_objs if x["compound_id"].startswith("LCAT_E_CMP_")}
                        if len(e_cmps) > 1:
                            continue
                        # Recompute neutral mass from monomer members
                        monos = [
                            (v[0]["canonical_mz"] - (POS_ADDUCT_MASS[ad] if pol == "Pos" else NEG_ADDUCT_MASS[ad]))
                            for ad, v in members.items()
                            if not ad.startswith("[2M")
                        ]
                        if len(monos) >= 2:
                            m_spread_da = max(monos) - min(monos)
                            m_med = float(np.median(monos))
                            if m_spread_da > max(0.0025, m_med * 6e-6):
                                continue
                        M_ref = float(np.median(monos)) if monos else M_est
                        # Compute MS2 corroboration across members
                        ms2_fids = [x["feature_id"] for x in f_objs if x["feature_id"] in vec_by_f]
                        max_ms2_cos = -1.0
                        for a_idx in range(len(ms2_fids)):
                            for b_idx in range(a_idx + 1, len(ms2_fids)):
                                bc, _, _ = pair_ms2_support(ms2_fids[a_idx], ms2_fids[b_idx])
                                if bc is not None and bc > max_ms2_cos:
                                    max_ms2_cos = bc
                        mean_drt = float(np.mean([v[2] for v in members.values()]))
                        has_primary = sum(1 for x in f_objs if x["quality_grade"] != "D")
                        # Require at least 1 primary MS2 feature (avoid noisy MS1-only-only pairs)
                        if has_primary == 0:
                            continue
                        # Score star for greedy disjoint selection
                        star_score = (
                            len(members),
                            1 if max_ms2_cos >= 0.40 else 0,
                            has_primary,
                            1 if e_cmps else 0,
                            -mean_drt,
                        )
                        candidate_stars.append({
                            "pol": pol,
                            "M": M_ref,
                            "rt": rt_c,
                            "members": members,
                            "e_cmp": next(iter(e_cmps)) if e_cmps else "",
                            "max_ms2_cos": max_ms2_cos,
                            "mean_drt": mean_drt,
                            "score": star_score,
                            "seed_rule": rname,
                        })

    # Greedy disjoint star assignment (highest-evidence stars win; NO chaining!)
    candidate_stars.sort(key=lambda s: s["score"], reverse=True)
    assigned_fids = set()
    accepted_groups = []
    grp_counter = 0

    for st in candidate_stars:
        # Filter to unassigned features
        avail = {ad: tup for ad, tup in st["members"].items() if tup[0]["feature_id"] not in assigned_fids}
        if len(avail) < 2:
            continue
        f_objs = [v[0] for v in avail.values()]
        if sum(1 for x in f_objs if x["quality_grade"] != "D") == 0:
            continue
        # Ensure still involves Fisher/Axygen
        if not any(("Fisher" in (x["containers_list"] or "") or "Axygen" in (x["containers_list"] or "")) for x in f_objs):
            continue
        # Check pairwise max RT span <= 0.12 min
        rts_g = [x["canonical_rt_dionex_min"] for x in f_objs]
        if max(rts_g) - min(rts_g) > 0.12:
            continue
        # Ensure we still don't merge 2 distinct LCAT_E_CMP_*
        e_cmps = {x["compound_id"] for x in f_objs if x["compound_id"].startswith("LCAT_E_CMP_")}
        if len(e_cmps) > 1:
            continue

        grp_counter += 1
        preserved_e = next(iter(e_cmps)) if e_cmps else ""
        # Anchor feature: prefer [M+H]+ / [M-H]-, then highest grade, then most containers
        def anchor_key(item):
            ad, tup = item
            x = tup[0]
            ad_rk = {"[M+H]+": 0, "[M-H]-": 0, "[M+NH4]+": 1, "[M+FA-H]-": 1, "[M+Na]+": 2, "[M+Cl]-": 2, "[M+K]+": 3}.get(ad, 5)
            return (0 if x["quality_grade"] != "D" else 1, ad_rk, x["quality_grade"], -x["n_containers"], x["feature_id"])

        sorted_m = sorted(avail.items(), key=anchor_key)
        anchor_ad, (anchor_f, _, _, _) = sorted_m[0]
        grp_id = preserved_e if preserved_e else f"V030_ADG_{st['pol'].upper()}_{grp_counter:04d}"

        # Confidence label
        n_mem = len(avail)
        if n_mem >= 3 or (st["max_ms2_cos"] >= 0.40 and n_mem >= 2):
            conf = "HIGH_MULTI_ADDUCT_LOCK"
        else:
            conf = "MEDIUM_PAIR_COELUTION"

        for ad, (fx, ppm_k, drt_k, _) in sorted_m:
            assigned_fids.add(fx["feature_id"])
            accepted_groups.append({
                "proposed_group_id": grp_id,
                "preserved_lcat_e_cmp_id": preserved_e,
                "feature_id": fx["feature_id"],
                "current_compound_id": fx["compound_id"],
                "polarity": st["pol"],
                "canonical_mz": fx["canonical_mz"],
                "canonical_rt_dionex_min": fx["canonical_rt_dionex_min"],
                "quality_grade": fx["quality_grade"],
                "containers_list": fx["containers_list"],
                "inferred_neutral_mass": round(st["M"], 5),
                "inferred_adduct": ad,
                "dm_ppm": round(ppm_k, 2),
                "drt_to_group_min": round(drt_k, 3),
                "group_size": n_mem,
                "anchor_feature_id": anchor_f["feature_id"],
                "group_max_ms2_cos": round(st["max_ms2_cos"], 4) if st["max_ms2_cos"] >= 0 else None,
                "confidence_flag": conf,
            })

    df_adg = pd.DataFrame(accepted_groups)
    out_csv = TIER3_DIR / "v030_adduct_groups.csv"
    df_adg.to_csv(out_csv, index=False)

    n_grps = df_adg["proposed_group_id"].nunique() if len(df_adg) else 0
    n_high = df_adg[df_adg["confidence_flag"] == "HIGH_MULTI_ADDUCT_LOCK"]["proposed_group_id"].nunique() if len(df_adg) else 0
    prio_ids = {f["feature_id"] for f in data["prio_unann"]}
    prio_locked = df_adg[df_adg["feature_id"].isin(prio_ids)] if len(df_adg) else pd.DataFrame()
    prio_high = prio_locked[prio_locked["confidence_flag"] == "HIGH_MULTI_ADDUCT_LOCK"] if len(prio_locked) else pd.DataFrame()
    e_preserved_used = df_adg[df_adg["preserved_lcat_e_cmp_id"] != ""]["preserved_lcat_e_cmp_id"].nunique() if len(df_adg) else 0

    print(f"  Wrote {out_csv}")
    print(f"  Total conservative adduct groups: {n_grps} ({len(df_adg)} features; {n_high} HIGH-lock groups; {e_preserved_used} anchored to existing LCAT_E_CMP_*)")
    print(f"  Priority unannotated features grouped: {len(prio_locked)} / {len(prio_ids)} ({len(prio_high)} HIGH-lock)")
    return df_adg


# =============================================================================
# PHASE 3: CONTINUOUS ELUTER TAGGING (POLICY A4)
# =============================================================================
def run_continuous_eluter_phase(data):
    print("\n=== PHASE 3: CONTINUOUS ELUTER TAGGING (>=5 RT-split features <=5 ppm, span >=5.0 min) ===")
    all_feats = data["all_feats"]
    usable_specs_by_f = data["usable_specs_by_f"]
    prio_unann_ids = {f["feature_id"] for f in data["prio_unann"]}

    # Precompute MS2 vectors
    vec_by_f = {}
    for fid, sl in usable_specs_by_f.items():
        bs = best_purity_spec(sl)
        if bs:
            vec_by_f[fid] = prep_vec(bs["peaks"], bs["precursor_mz"], True, 50.0)

    # Cluster by (polarity, canonical_mz within <=5 ppm, max cluster spread <=10 ppm)
    by_pol = defaultdict(list)
    for f in all_feats:
        by_pol[f["polarity"]].append(f)

    bleed_info = {}  # fid -> dict
    bleed_clusters = []
    cid = 0

    for pol, flist in by_pol.items():
        flist.sort(key=lambda x: x["canonical_mz"])
        clusters = []
        cur = []
        for f in flist:
            if not cur:
                cur = [f]
            else:
                prev_mz = cur[-1]["canonical_mz"]
                first_mz = cur[0]["canonical_mz"]
                mz = f["canonical_mz"]
                if (mz - prev_mz) / prev_mz * 1e6 <= 5.0 and (mz - first_mz) / first_mz * 1e6 <= 10.0:
                    cur.append(f)
                else:
                    clusters.append(cur)
                    cur = [f]
        if cur:
            clusters.append(cur)

        for cl in clusters:
            if len(cl) < 5:
                continue
            rts = [x["canonical_rt_dionex_min"] for x in cl if x["canonical_rt_dionex_min"] is not None]
            if not rts:
                continue
            rt_span = max(rts) - min(rts)
            if rt_span < 5.0:
                continue
            # Also require at least 5 distinct RT slices (>=0.25m apart) to exclude narrow single-peak multi-grade duplicates
            rts_s = sorted(rts)
            distinct_slices = 1
            last_rt = rts_s[0]
            for r in rts_s[1:]:
                if r - last_rt >= 0.25:
                    distinct_slices += 1
                    last_rt = r
            if distinct_slices < 5:
                continue

            # Check MS2 consistency among MS2-bearing members (guard against unrelated structural isomers!)
            ms2_fids = [x["feature_id"] for x in cl if x["feature_id"] in vec_by_f]
            med_cos = None
            if len(ms2_fids) >= 2:
                sample = ms2_fids if len(ms2_fids) <= 25 else [ms2_fids[int(k * (len(ms2_fids) - 1) / 24)] for k in range(25)]
                cos_vals = []
                for a in range(len(sample)):
                    for b in range(a + 1, len(sample)):
                        c, _ = exact_cos(vec_by_f[sample[a]], vec_by_f[sample[b]], 0.02)
                        cos_vals.append(c)
                med_cos = float(np.median(cos_vals)) if cos_vals else None

            # Conservative guard:
            # - If >=3 MS2 members exist, require median pairwise MS2 cosine >= 0.60 (proves same continuous ion, not distinct isomers!)
            # - If <3 MS2 members (MS1-dominated), require >=8 distinct RT slices spanning >=10.0 min
            if len(ms2_fids) >= 3:
                if med_cos is None or med_cos < 0.60:
                    continue
            else:
                if distinct_slices < 8 or rt_span < 10.0:
                    continue

            cid += 1
            bl_id = f"BLEED_{pol.upper()}_{cid:03d}"
            # Representative feature: highest grade, most containers, median RT
            med_rt = float(np.median(rts))
            rep = sorted(
                cl,
                key=lambda x: (
                    0 if x["quality_grade"] == "A" else (1 if x["quality_grade"] == "B" else (2 if x["quality_grade"] == "C" else 3)),
                    -x["n_containers"],
                    abs((x["canonical_rt_dionex_min"] or 0.0) - med_rt),
                ),
            )[0]
            n_prio = sum(1 for x in cl if x["feature_id"] in prio_unann_ids)
            bleed_clusters.append({
                "bleed_cluster_id": bl_id,
                "polarity": pol,
                "mean_mz": round(float(np.mean([x["canonical_mz"] for x in cl])), 5),
                "n_features_total": len(cl),
                "n_primary_ms2": sum(1 for x in cl if x["quality_grade"] != "D"),
                "n_priority_unann": n_prio,
                "rt_min": round(min(rts), 2),
                "rt_max": round(max(rts), 2),
                "rt_span_min": round(rt_span, 2),
                "median_ms2_cos": round(med_cos, 4) if med_cos is not None else None,
                "rep_feature_id": rep["feature_id"],
            })
            for x in cl:
                bleed_info[x["feature_id"]] = {
                    "elution_profile": "continuous_bleed",
                    "bleed_cluster_id": bl_id,
                    "bleed_n_features": len(cl),
                    "bleed_rt_span_min": round(rt_span, 2),
                    "bleed_median_ms2_cos": round(med_cos, 4) if med_cos is not None else None,
                    "bleed_rep_feature_id": rep["feature_id"],
                }

    rows = []
    for f in all_feats:
        fid = f["feature_id"]
        bi = bleed_info.get(fid)
        rows.append({
            "feature_id": fid,
            "polarity": f["polarity"],
            "canonical_mz": f["canonical_mz"],
            "canonical_rt_dionex_min": f["canonical_rt_dionex_min"],
            "quality_grade": f["quality_grade"],
            "is_cross_container": f["is_cross_container"],
            "is_priority_unann": 1 if fid in prio_unann_ids else 0,
            "containers_list": f["containers_list"],
            "elution_profile": bi["elution_profile"] if bi else "chromatographic_peak",
            "bleed_cluster_id": bi["bleed_cluster_id"] if bi else "",
            "bleed_n_features": bi["bleed_n_features"] if bi else 1,
            "bleed_rt_span_min": bi["bleed_rt_span_min"] if bi else 0.0,
            "bleed_median_ms2_cos": bi["bleed_median_ms2_cos"] if bi else None,
            "bleed_rep_feature_id": bi["bleed_rep_feature_id"] if bi else fid,
        })

    df_bleed = pd.DataFrame(rows)
    out_csv = TIER3_DIR / "v030_continuous_eluters.csv"
    df_bleed.to_csv(out_csv, index=False)

    bleed_clusters.sort(key=lambda x: (-x["n_priority_unann"], -x["n_features_total"]))
    with open(TIER3_DIR / "v030_continuous_eluters_summary.json", "w", encoding="utf-8") as fh:
        json.dump({
            "n_bleed_clusters": len(bleed_clusters),
            "n_bleed_features_all_11975": int((df_bleed["elution_profile"] == "continuous_bleed").sum()),
            "n_bleed_features_primary_ms2": int(((df_bleed["elution_profile"] == "continuous_bleed") & (df_bleed["quality_grade"] != "D")).sum()),
            "n_bleed_features_priority_unann": int(((df_bleed["elution_profile"] == "continuous_bleed") & (df_bleed["is_priority_unann"] == 1)).sum()),
            "top25_clusters": bleed_clusters[:25],
        }, fh, indent=2)

    print(f"  Wrote {out_csv}")
    print(f"  Verified continuous_bleed clusters: {len(bleed_clusters)} | all={int((df_bleed['elution_profile']=='continuous_bleed').sum())}/11975 | prio_unann={int(((df_bleed['elution_profile']=='continuous_bleed')&(df_bleed['is_priority_unann']==1)).sum())}/1804")
    return df_bleed


# =============================================================================
# PHASE 4: CUSTOM Si/PDMS + POLYMER KMD + DIAGNOSTIC MOTIFS + SUBFORMULA CLOSURE
# =============================================================================
def find_kmd_chains_generic(feat_list, step_mass, step_label, kmd_tol=0.006, min_len=3):
    feat_map = {f["feature_id"]: f for f in feat_list}
    by_pol = defaultdict(list)
    for f in feat_list:
        by_pol[f["polarity"]].append(f)

    fid_to_chain = {}
    chains = []
    cid = 0
    for pol, flist in by_pol.items():
        mz_sorted = sorted(flist, key=lambda x: x["canonical_mz"])
        mzs = [x["canonical_mz"] for x in mz_sorted]
        adj = defaultdict(set)
        for i, fi in enumerate(mz_sorted):
            target = fi["canonical_mz"] + step_mass
            lo = bisect.bisect_left(mzs, target - kmd_tol)
            hi = bisect.bisect_right(mzs, target + kmd_tol)
            rti = fi["canonical_rt_dionex_min"]
            if rti is None:
                continue
            for j in range(lo, hi):
                fj = mz_sorted[j]
                rtj = fj["canonical_rt_dionex_min"]
                if rtj is not None and (-0.15 <= (rtj - rti) <= 4.0):
                    adj[fi["feature_id"]].add(fj["feature_id"])
                    adj[fj["feature_id"]].add(fi["feature_id"])
        seen = set()
        for f in mz_sorted:
            fid = f["feature_id"]
            if fid in seen or fid not in adj:
                continue
            comp = []
            q = [fid]
            seen.add(fid)
            while q:
                u = q.pop()
                comp.append(u)
                for v in adj[u]:
                    if v not in seen:
                        seen.add(v)
                        q.append(v)
            steps = sorted({round(feat_map[u]["canonical_mz"] / step_mass) for u in comp})
            if len(steps) >= min_len:
                cid += 1
                ch_id = f"KMD_{step_label}_{pol.upper()}_{cid:03d}"
                comp_sorted = sorted(comp, key=lambda u: feat_map[u]["canonical_mz"])
                chains.append({
                    "chain_id": ch_id,
                    "step_label": step_label,
                    "step_mass": step_mass,
                    "polarity": pol,
                    "n_steps": len(steps),
                    "n_features": len(comp_sorted),
                    "mz_min": round(feat_map[comp_sorted[0]]["canonical_mz"], 4),
                    "mz_max": round(feat_map[comp_sorted[-1]]["canonical_mz"], 4),
                    "members": comp_sorted,
                })
                for u in comp_sorted:
                    fid_to_chain[u] = (ch_id, len(steps))
    return fid_to_chain, chains


def parse_formula(form_str):
    counts = defaultdict(int)
    for elem, num in re.findall(r"([A-Z][a-z]?)(\d*)", form_str or ""):
        counts[elem] += int(num) if num else 1
    return dict(counts)


def subformula_closure_check(peaks, prec_mz, form_str, adduct_str, ppm_tol=10.0):
    """
    Verify how many MS2 non-precursor peaks (>=5%) are exact monoisotopic subformulas
    of the precursor ion formula (element bounds <= ion counts, valid RDBE >= -0.5).
    Fast exact enumeration for C,H,N,O,P,S,Si,F,Cl,Br,Na,K.
    """
    if not form_str or not peaks:
        return 0, 0, 0.0
    ion_counts = parse_formula(form_str)
    # Adjust neutral formula -> ion formula based on adduct
    if adduct_str == "[M+H]+":
        ion_counts["H"] = ion_counts.get("H", 0) + 1
    elif adduct_str == "[M+NH4]+":
        ion_counts["N"] = ion_counts.get("N", 0) + 1
        ion_counts["H"] = ion_counts.get("H", 0) + 4
    elif adduct_str == "[M+Na]+":
        ion_counts["Na"] = ion_counts.get("Na", 0) + 1
    elif adduct_str == "[M+K]+":
        ion_counts["K"] = ion_counts.get("K", 0) + 1
    elif adduct_str == "[M-H]-":
        ion_counts["H"] = max(0, ion_counts.get("H", 0) - 1)
    elif adduct_str == "[M+FA-H]-":
        ion_counts["C"] = ion_counts.get("C", 0) + 1
        ion_counts["H"] = ion_counts.get("H", 0) + 1
        ion_counts["O"] = ion_counts.get("O", 0) + 2

    sig_pks = [(m, i) for m, i in peaks if i >= 5.0 and abs(m - prec_mz) > 0.5]
    if not sig_pks:
        return 0, 0, 0.0

    # Keep only elements present in ion_counts; skip huge combinatorial explosions (>800 Da with many heteroatoms)
    el_mass = {
        "C": M_C, "H": M_H, "N": M_N, "O": M_O, "P": M_P, "S": M_S,
        "Si": M_SI, "F": 18.99840316273, "Cl": M_CL, "Br": 78.9183376,
        "I": 126.9044719, "Na": M_NA, "K": M_K,
    }
    # Heavy elements other than C,H
    heavies = [(e, ion_counts[e], el_mass[e]) for e in ion_counts if e not in ("C", "H") and e in el_mass and ion_counts[e] > 0]
    max_c = ion_counts.get("C", 0)
    max_h = ion_counts.get("H", 0)

    # Bound heavy combinations to <= 2000 for speed
    comb_prod = 1
    for _, cnt, _ in heavies:
        comb_prod *= (cnt + 1)
    if comb_prod > 4000 or max_c > 80:
        return 0, len(sig_pks), -1.0

    # Precompute heavy combos: (mass, valence_contrib)
    heavy_combos = [(0.0, 0, 0)]  # (mass, n_N_P, n_Si_C_like)
    for e, cnt, em in heavies:
        nxt = []
        for hm, np_cnt, si_cnt in heavy_combos:
            for k in range(cnt + 1):
                nxt.append((
                    hm + k * em,
                    np_cnt + (k if e in ("N", "P") else 0),
                    si_cnt + (k if e == "Si" else 0),
                ))
        heavy_combos = nxt

    is_pos = (adduct_str or "").endswith("+")
    e_shift = -M_E if is_pos else M_E

    explained = 0
    for m, _ in sig_pks:
        tol = max(0.003, m * ppm_tol * 1e-6)
        found = False
        for hm, np_cnt, si_cnt in heavy_combos:
            rem = m - e_shift - hm
            if rem < -0.01:
                continue
            # rem = c*12 + h*1.007825
            # Try feasible integer c around rem/12
            c_hi = min(max_c, int((rem + tol) / 12.0))
            # Minimum c from max H: h <= min(max_h, 2*(c+si_cnt) + np_cnt + 3)
            for c in range(c_hi, -1, -1):
                h_rem = rem - 12.0 * c
                if h_rem < -tol:
                    continue
                h = int(round(h_rem / M_H))
                if h > max_h or h > 2 * (c + si_cnt) + np_cnt + 4:
                    break
                if h >= 0 and abs(h_rem - h * M_H) <= tol:
                    # RDBE check: (c + si_cnt) - h/2 + np_cnt/2 + 1 >= -0.5
                    rdbe = (c + si_cnt) - 0.5 * h + 0.5 * np_cnt + 1.0
                    if rdbe >= -0.5:
                        found = True
                        break
            if found:
                break
        if found:
            explained += 1
    return explained, len(sig_pks), round(explained / len(sig_pks), 4)


def run_kmd_si_motif_phase(data):
    print("\n=== PHASE 4: CUSTOM Si/PDMS + POLYMER KMD + DIAGNOSTIC MOTIFS (ALL 6,434 UNANN) ===")
    pms2 = data["pms2"]
    pms2_unann = data["pms2_unann"]
    usable_specs_by_f = data["usable_specs_by_f"]

    # KMD chains across ALL 6,585 primary MS2 (so annotated anchors also connect chains!)
    kmd_peg, ch_peg = find_kmd_chains_generic(pms2, 44.026215, "PEG", 0.006, 3)
    kmd_ppg, ch_ppg = find_kmd_chains_generic(pms2, 58.041865, "PPG", 0.006, 3)
    kmd_pp, ch_pp = find_kmd_chains_generic(pms2, 42.046950, "PP", 0.006, 3)
    kmd_pdms, ch_pdms = find_kmd_chains_generic(pms2, 74.018794, "PDMS", 0.006, 3)
    kmd_c2h4, ch_c2h4 = find_kmd_chains_generic(pms2, 28.031300, "C2H4", 0.005, 3)
    kmd_ch2, ch_ch2 = find_kmd_chains_generic(pms2, 14.015650, "CH2", 0.005, 4)

    print(f"  KMD chains (all 6,585): PEG={len(ch_peg)}/{len(kmd_peg)} | PPG={len(ch_ppg)}/{len(kmd_ppg)} | PP(+42.047)={len(ch_pp)}/{len(kmd_pp)} | PDMS={len(ch_pdms)}/{len(kmd_pdms)} | C2H4={len(ch_c2h4)}/{len(kmd_c2h4)} | CH2(>4)={len(ch_ch2)}/{len(kmd_ch2)}")

    def has_ion(pks, target, tol=0.006, min_int=5.0):
        return any(abs(m - target) <= tol and inten >= min_int for m, inten in pks)

    def count_ions(pks, targets, tol=0.006, min_int=5.0):
        return sum(1 for t in targets if has_ion(pks, t, tol, min_int))

    def has_nl(pks, pmz, nl, tol=0.010, min_int=5.0):
        return any(abs((pmz - m) - nl) <= tol and inten >= min_int for m, inten in pks)

    def has_pair_diff(pks, diff, tol=0.008, min_int=5.0):
        sig = [m for m, inten in pks if inten >= min_int]
        for i in range(len(sig)):
            for j in range(i + 1, len(sig)):
                if abs(abs(sig[j] - sig[i]) - diff) <= tol:
                    return True
        return False

    PDMS_DIAG_IONS = [73.0468, 147.0656, 207.0323, 221.0844, 281.0511, 299.0617, 355.0699, 371.1012, 429.0887]

    rows = []
    si_confirmed = 0
    for f in pms2_unann:
        fid = f["feature_id"]
        pol = f["polarity"]
        mz = float(f["canonical_mz"])
        sl = usable_specs_by_f.get(fid, [])
        bs = best_purity_spec(sl)

        motifs = set()
        pdms_diag_count = 0
        si_match_name = ""
        si_match_formula = ""
        si_match_adduct = ""
        si_match_ppm = None
        si_closure_frac = None

        for s in sl:
            pks = s["peaks"]
            pmz = float(s["precursor_mz"])
            if pol == "Pos":
                # PDMS diagnostic count
                pdc = count_ions(pks, PDMS_DIAG_IONS, 0.006, 5.0)
                if has_pair_diff(pks, 74.01879, 0.008, 5.0):
                    pdc += 1
                if pdc > pdms_diag_count:
                    pdms_diag_count = pdc

                peg_n = count_ions(pks, [89.0597, 133.0859, 177.1121, 221.1383, 265.1646], 0.006, 5.0)
                if peg_n >= 2 or (peg_n >= 1 and has_pair_diff(pks, 44.02621, 0.008, 5.0)) or has_ion(pks, 133.0859, 0.005, 10.0) or has_ion(pks, 89.0597, 0.005, 15.0):
                    motifs.add("PEG_ethoxylate")
                ppg_n = count_ions(pks, [59.0491, 117.0910, 175.1329, 233.1747], 0.005, 5.0)
                if ppg_n >= 2 or (ppg_n >= 1 and has_pair_diff(pks, 58.04186, 0.008, 5.0)) or has_ion(pks, 117.0910, 0.005, 10.0) or has_ion(pks, 59.0491, 0.004, 15.0):
                    motifs.add("PPG_propoxylate")
                if pdc >= 2 or has_ion(pks, 73.0468, 0.005, 10.0) or has_ion(pks, 207.0323, 0.006, 8.0) or has_ion(pks, 281.0511, 0.006, 8.0) or has_ion(pks, 355.0699, 0.006, 8.0):
                    motifs.add("PDMS_siloxane")
                if has_ion(pks, 149.0233, 0.005, 5.0) or has_ion(pks, 167.0339, 0.005, 8.0) or count_ions(pks, [121.0284, 105.0335, 149.0233], 0.005, 5.0) >= 2:
                    motifs.add("Phthalate_benzoate")
                tbu_ions = count_ions(pks, [205.1587, 219.1743, 233.0365, 327.0781, 383.1407, 439.2033, 495.2659, 551.3285, 607.3911, 311.0832, 367.1458, 423.2084, 479.2710], 0.008, 5.0)
                if tbu_ions >= 1 or (has_nl(pks, pmz, 56.0626, 0.008, 5.0) and (has_nl(pks, pmz, 112.1252, 0.012, 5.0) or has_pair_diff(pks, 56.0626, 0.008, 8.0))):
                    motifs.add("tBu_phenolic_phosphite")
                # EBS bis-amide diagnostic (537.535/565.567/593.598 -> 282.279 / 310.310)
                if any(abs(pmz - t) <= 0.008 for t in (537.5354, 565.5667, 593.5980)) and (has_ion(pks, 282.2791, 0.008, 15.0) or has_ion(pks, 310.3104, 0.008, 15.0)):
                    motifs.add("EBS_bis_amide")
                amide_n = count_ions(pks, [60.0444, 74.0600, 88.0757, 102.0913], 0.005, 5.0)
                if amide_n >= 2 or has_ion(pks, 60.0444, 0.004, 10.0) or has_ion(pks, 74.0600, 0.004, 10.0) or (has_nl(pks, pmz, 17.02655, 0.008, 5.0) and amide_n >= 1):
                    motifs.add("Fatty_amide")
                if count_ions(pks, [58.0651, 72.0808, 86.0964, 100.1121, 106.0863, 132.1019, 150.1125], 0.005, 5.0) >= 1:
                    motifs.add("Alkylamine_quat_ethoxamine")
                if count_ions(pks, [98.9842, 80.9736, 155.0312, 126.9999, 97.005, 78.994, 82.989], 0.006, 5.0) >= 1:
                    motifs.add("Organophosphate")
                if count_ions(pks, [91.0542, 105.0699, 119.0855, 133.0648, 133.1012, 135.0804, 117.0699, 77.0386], 0.005, 5.0) >= 2 or has_ion(pks, 119.0855, 0.005, 12.0) or has_ion(pks, 135.0804, 0.005, 12.0):
                    motifs.add("Alkylbenzene_styrenic_cumyl")
                if count_ions(pks, [55.0542, 57.0699, 69.0699, 71.0855, 83.0855, 85.1012, 97.1012, 99.1168], 0.005, 5.0) >= 3:
                    motifs.add("Hydrocarbon_polyolefin_wax")
                if has_pair_diff(pks, 67.98742, 0.008, 5.0):
                    motifs.add("NaFormate_cluster")
                # Endogenous lipid motif (excluding EBS bis-amide trap!)
                if has_ion(pks, 184.0733, 0.005, 5.0) or has_ion(pks, 369.3516, 0.007, 5.0):
                    motifs.add("Endogenous_lipid_motif")
                if pmz >= 500 and count_ions(pks, [523.4721, 551.5034, 565.5190, 577.5190, 579.5347, 605.5503, 607.5660, 635.5973], 0.008, 5.0) >= 1:
                    motifs.add("Endogenous_lipid_motif")
                if pmz >= 290 and count_ions(pks, [239.2369, 267.2682, 265.2526, 313.2737, 341.3050], 0.006, 8.0) >= 1:
                    motifs.add("Endogenous_lipid_motif")
            else:
                if count_ions(pks, [96.9696, 78.9591, 80.9747, 62.9641], 0.006, 5.0) >= 1:
                    motifs.add("Organophosphate")
                if has_ion(pks, 205.1598, 0.006, 5.0) or has_ion(pks, 473.2826, 0.008, 5.0) or has_nl(pks, pmz, 56.0626, 0.010, 5.0):
                    motifs.add("tBu_phenolic_phosphite")
                if has_ion(pks, 121.0295, 0.005, 8.0) or has_ion(pks, 147.0088, 0.005, 8.0):
                    motifs.add("Phthalate_benzoate")
                fa_neg = [227.2017, 255.2330, 283.2643, 281.2486, 279.2330, 311.2956, 339.3269]
                if count_ions(pks, fa_neg, 0.006, 5.0) >= 1 or any(abs(pmz - fm) <= 0.006 for fm in fa_neg):
                    motifs.add("Endogenous_lipid_motif")

        if fid in kmd_peg: motifs.add("PEG_ethoxylate")
        if fid in kmd_ppg: motifs.add("PPG_propoxylate")
        if fid in kmd_pp: motifs.add("PP_oligomer_C3H6")
        if fid in kmd_pdms: motifs.add("PDMS_siloxane")

        # Dedicated Si / PDMS exact-mass + diagnostic fragment match (solves msbuddy No-Si!)
        if pol == "Pos" and (pdms_diag_count >= 1 or fid in kmd_pdms):
            tol = mz * 10e-6
            lo = bisect.bisect_left(PDMS_TEMPLATE_MZS, mz - tol)
            hi = bisect.bisect_right(PDMS_TEMPLATE_MZS, mz + tol)
            best_t = None
            for idx in range(lo, hi):
                t = PDMS_TEMPLATES[idx]
                ppm = (mz - t[0]) / t[0] * 1e6
                if best_t is None or abs(ppm) < abs(best_t[0]):
                    best_t = (ppm, t)
            if best_t is not None and (pdms_diag_count >= 2 or (pdms_diag_count >= 1 and abs(best_t[0]) <= 5.0)):
                si_match_ppm = round(best_t[0], 2)
                si_match_name = best_t[1][1]
                si_match_formula = best_t[1][2]
                si_match_adduct = best_t[1][3]
                si_confirmed += 1
                if bs:
                    ex_n, tot_n, frac = subformula_closure_check(bs["peaks"], bs["precursor_mz"], si_match_formula, si_match_adduct, 12.0)
                    si_closure_frac = frac if frac >= 0 else None

        kmd_tags = []
        for lbl, mp in [("PEG", kmd_peg), ("PPG", kmd_ppg), ("PP", kmd_pp), ("PDMS", kmd_pdms), ("C2H4", kmd_c2h4), ("CH2", kmd_ch2)]:
            if fid in mp:
                kmd_tags.append(f"{mp[fid][0]}(n={mp[fid][1]})")

        rows.append({
            "feature_id": fid,
            "polarity": pol,
            "canonical_mz": mz,
            "canonical_rt_dionex_min": f["canonical_rt_dionex_min"],
            "quality_grade": f["quality_grade"],
            "is_cross_container": f["is_cross_container"],
            "best_spec_id": bs["spectrum_id"] if bs else "",
            "best_spec_purity": bs["precursor_purity"] if bs else None,
            "best_spec_instrument": bs["instrument"] if bs else "",
            "motifs": ";".join(sorted(motifs)),
            "n_motifs": len(motifs),
            "kmd_chains": ";".join(kmd_tags),
            "pdms_diag_ion_count": pdms_diag_count,
            "si_engine_match_name": si_match_name,
            "si_engine_formula": si_match_formula,
            "si_engine_adduct": si_match_adduct,
            "si_engine_ppm": si_match_ppm,
            "si_engine_subformula_closure": si_closure_frac,
        })

    df_kmd_si = pd.DataFrame(rows)
    out_pq = TIER3_DIR / "tier3_kmd_si_motifs_6434.parquet"
    df_kmd_si.to_parquet(out_pq, index=False)

    kmd_summary = {
        "n_unann_evaluated": len(df_kmd_si),
        "n_si_pdms_confirmed": si_confirmed,
        "chains": {
            "PEG": {"n_chains": len(ch_peg), "n_features_all6585": len(kmd_peg)},
            "PPG": {"n_chains": len(ch_ppg), "n_features_all6585": len(kmd_ppg)},
            "PP_C3H6": {"n_chains": len(ch_pp), "n_features_all6585": len(kmd_pp)},
            "PDMS": {"n_chains": len(ch_pdms), "n_features_all6585": len(kmd_pdms)},
            "C2H4": {"n_chains": len(ch_c2h4), "n_features_all6585": len(kmd_c2h4)},
            "CH2_ge4": {"n_chains": len(ch_ch2), "n_features_all6585": len(kmd_ch2)},
        },
        "top_pdms_chains": ch_pdms[:15],
        "top_pp_chains": sorted(ch_pp, key=lambda x: -x["n_features"])[:15],
    }
    with open(TIER3_DIR / "tier3_kmd_si_summary.json", "w", encoding="utf-8") as fh:
        json.dump(kmd_summary, fh, indent=2)
    print(f"  Wrote {out_pq} | Dedicated Si/PDMS formula matches confirmed: {si_confirmed}")
    return df_kmd_si


# =============================================================================
# PHASE 5: MSBUDDY 2.1.2 FORMULA ANNOTATION (1,804 PRIORITY UNANN + SPLIT SLICES)
# =============================================================================
def run_msbuddy_phase(data, df_adg=None):
    print("\n=== PHASE 5: MSBUDDY 2.1.2 FORMULA ANNOTATION (1,804 PRIORITY UNANN + SPLIT SLICES) ===")
    try:
        from msbuddy import Msbuddy, MsbuddyConfig
        from msbuddy.base import MetaFeature, Spectrum
    except ImportError as e:
        print(f"  [SKIP] msbuddy not installed yet: {e}")
        return None

    t0 = time.time()
    prio_unann = data["prio_unann"]
    usable_specs_by_f = data["usable_specs_by_f"]
    all_specs_by_id = {s["spectrum_id"]: s for s in data["all_specs"]}

    # Load adduct locks if available
    adduct_lock = {}
    if df_adg is None and (TIER3_DIR / "v030_adduct_groups.csv").exists():
        df_adg = pd.read_csv(TIER3_DIR / "v030_adduct_groups.csv")
    if df_adg is not None and len(df_adg):
        for _, row in df_adg.iterrows():
            if row["confidence_flag"] == "HIGH_MULTI_ADDUCT_LOCK" and not str(row["inferred_adduct"]).startswith("[2M"):
                adduct_lock[row["feature_id"]] = str(row["inferred_adduct"])

    # Build query items: all 1,804 priority unann + 2 split slices for LCAT_MC_POS_0010 + LCAT_E_POS_0491
    query_specs = []  # (query_id, feature_id, pol, spec_dict, locked_adduct)
    for f in prio_unann:
        fid = f["feature_id"]
        bs = best_purity_spec(usable_specs_by_f.get(fid, []))
        if not bs:
            continue
        query_specs.append((fid, fid, f["polarity"], bs, adduct_lock.get(fid, "")))

    # Add explicit split slices for LCAT_MC_POS_0010 (3.086m & 3.591m) and LCAT_E_POS_0491 (6.719m & 7.166m)
    for qid, parent_fid, sid in [
        ("LCAT_MC_POS_0010_3p09m", "LCAT_MC_POS_0010", "LCAT_MC_SPEC_03365"),
        ("LCAT_MC_POS_0010_3p59m", "LCAT_MC_POS_0010", "LCAT_MC_SPEC_03366"),
        ("LCAT_E_POS_0491_6p72m", "LCAT_E_POS_0491", "LCAT_MC_SPEC_00618"),
        ("LCAT_E_POS_0491_7p17m", "LCAT_E_POS_0491", "LCAT_MC_SPEC_00619"),
    ]:
        if sid in all_specs_by_id:
            s = all_specs_by_id[sid]
            query_specs.append((qid, parent_fid, s["polarity"], s, "[M+H]+"))

    # Group by (analyzer_class, polarity, adduct_str) for clean msbuddy batch execution
    # Test standard adducts: if locked, test locked adduct ONLY; else test [M+H]+ (Pos) / [M-H]- (Neg) first,
    # and if estimated_fdr > 0.20 or no formula found, test [M+NH4]+ and [M+Na]+ (Pos) or [M+FA-H]- (Neg)!
    def build_meta_features(items, force_adduct=None):
        mfs = []
        valid_items = []
        for idx, (qid, fid, pol, s, locked) in enumerate(items):
            pmz = float(s["obs_prec_mz"] if s["obs_prec_mz"] is not None else s["precursor_mz"])
            if pmz >= 1500.0:
                continue
            pks = [(m, i) for m, i in s["peaks"] if i >= 0.5]
            if not pks:
                continue
            mz_arr = np.array([p[0] for p in pks], dtype=np.float64)
            int_arr = np.array([p[1] for p in pks], dtype=np.float64)
            rt_sec = float(s["dionex_rt_min"] or 0.0) * 60.0
            ad = force_adduct or locked or ("[M+H]+" if pol == "Pos" else "[M-H]-")
            sp = Spectrum(mz_array=mz_arr, int_array=int_arr)
            mf = MetaFeature(
                identifier=qid,
                mz=pmz,
                charge=1 if pol == "Pos" else -1,
                adduct=ad,
                rt=rt_sec,
                ms2=sp,
            )
            mfs.append(mf)
            valid_items.append((qid, fid, pol, s, ad))
        return mfs, valid_items

    def run_batch(items, instr_type, force_adduct=None):
        if not items:
            return {}
        mfs, vitems = build_meta_features(items, force_adduct=force_adduct)
        if not mfs:
            return {}
        cfg = MsbuddyConfig(
            ms_instr=instr_type,
            ppm=True,
            ms1_tol=5.0 if instr_type == "orbitrap" else 10.0,
            ms2_tol=10.0 if instr_type == "orbitrap" else 15.0,
            halogen=False,  # MS2-only queries (ms1=None): disable halogens to prevent Cl/Br hallucinations & 60x slowdown
            timeout_secs=3.0,
            batch_size=500,
            parallel=False,  # Avoid Windows multiprocessing onnxruntime DLL load-order crash
        )
        engine = Msbuddy(cfg)
        engine.add_data(mfs)
        engine.annotate_formula()
        res_map = {}
        for mf, (qid, fid, pol, s, ad) in zip(engine.data, vitems):
            cand_list = mf.candidate_formula_list or []
            if cand_list:
                top = cand_list[0]
                f_str = str(top.formula)
                fdr = getattr(top, "estimated_fdr", None)
                if fdr is not None and (math.isnan(fdr) or math.isinf(fdr)):
                    fdr = None
                norm_score = getattr(top, "normed_estimated_prob", None)
                if norm_score is None:
                    norm_score = getattr(top, "estimated_prob", None)
                ppm_err = getattr(top, "mz_error", None)
                if ppm_err is None or (isinstance(ppm_err, float) and (math.isnan(ppm_err) or math.isinf(ppm_err))):
                    ppm_err = 0.0
                db_ex = bool(getattr(top, "db_existed", False))
                ex_n, tot_n, cl_frac = subformula_closure_check(s["peaks"], float(s["precursor_mz"]), f_str, ad, 10.0 if instr_type == "orbitrap" else 15.0)
                res_map[qid] = {
                    "query_id": qid,
                    "feature_id": fid,
                    "polarity": pol,
                    "spectrum_id": s["spectrum_id"],
                    "instrument": s["instrument"],
                    "ms_instr_cfg": instr_type,
                    "precursor_mz": float(mf.mz),
                    "precursor_purity": s["precursor_purity"],
                    "adduct_used": ad,
                    "adduct_was_locked": 1 if (force_adduct is None and adduct_lock.get(fid)) else 0,
                    "msbuddy_formula": f_str,
                    "msbuddy_fdr": round(float(fdr), 4) if fdr is not None else None,
                    "msbuddy_prob": round(float(norm_score), 4) if norm_score is not None else None,
                    "msbuddy_ppm_err": round(float(ppm_err), 2),
                    "msbuddy_db_existed": 1 if db_ex else 0,
                    "msbuddy_n_candidates": len(cand_list),
                    "subform_explained_gt5pct": ex_n,
                    "subform_total_gt5pct": tot_n,
                    "subform_closure_frac": cl_frac if cl_frac >= 0 else None,
                    "top3_formulas": ";".join(str(c.formula) for c in cand_list[:3]),
                }
        return res_map

    # Split into orbitrap vs qtof
    orb_items = [x for x in query_specs if "Orbitrap" in (x[3]["analyzer_type"] or "")]
    qtof_items = [x for x in query_specs if "Orbitrap" not in (x[3]["analyzer_type"] or "")]

    print(f"  Running msbuddy Pass 1 (locked or [M+H]+/[M-H]-): orb={len(orb_items)}, qtof={len(qtof_items)}")
    results = {}
    results.update(run_batch(orb_items, "orbitrap", force_adduct=None))
    results.update(run_batch(qtof_items, "qtof", force_adduct=None))

    # Pass 2: For unlocked features OR locked features where locked adduct failed/had poor FDR/closure,
    # test fallback adducts ([M+H]+, [M+NH4]+, [M+Na]+ in Pos; [M-H]-, [M+FA-H]- in Neg) so an adduct
    # coincidence can never leave a feature without a valid formula!
    def needs_alt(qid, locked):
        r = results.get(qid)
        if r is None:
            return True
        fdr = r["msbuddy_fdr"]
        cl = r["subform_closure_frac"]
        if locked:
            # Override lock only if locked adduct completely failed or gave very poor FDR (>0.35) & closure (<0.35)
            return (fdr is None or fdr > 0.35) and (cl is None or cl < 0.35)
        if fdr is not None and fdr > 0.25:
            return True
        if cl is not None and cl < 0.50:
            return True
        return False

    for alt_ad, pol_filter in [("[M+H]+", "Pos"), ("[M+NH4]+", "Pos"), ("[M+Na]+", "Pos"), ("[M-H]-", "Neg"), ("[M+FA-H]-", "Neg")]:
        retry_orb = [x for x in orb_items if x[2] == pol_filter and needs_alt(x[0], x[4]) and (results.get(x[0], {}).get("adduct_used") != alt_ad)]
        retry_qtof = [x for x in qtof_items if x[2] == pol_filter and needs_alt(x[0], x[4]) and (results.get(x[0], {}).get("adduct_used") != alt_ad)]
        if not retry_orb and not retry_qtof:
            continue
        print(f"  Running msbuddy Pass 2 ({alt_ad}): orb={len(retry_orb)}, qtof={len(retry_qtof)}")
        alt_res = {}
        alt_res.update(run_batch(retry_orb, "orbitrap", force_adduct=alt_ad))
        alt_res.update(run_batch(retry_qtof, "qtof", force_adduct=alt_ad))
        for qid, ar in alt_res.items():
            cur = results.get(qid)
            if cur is None:
                results[qid] = ar
            else:
                # Replace only if strictly better FDR (by >=0.05) or much better closure (+0.20) at comparable/better FDR
                c_fdr = cur["msbuddy_fdr"] if cur["msbuddy_fdr"] is not None else 1.0
                a_fdr = ar["msbuddy_fdr"] if ar["msbuddy_fdr"] is not None else 1.0
                c_cl = cur["subform_closure_frac"] if cur["subform_closure_frac"] is not None else 0.0
                a_cl = ar["subform_closure_frac"] if ar["subform_closure_frac"] is not None else 0.0
                if (a_fdr + 0.05 < c_fdr) or (a_fdr <= c_fdr + 0.02 and a_cl >= c_cl + 0.20):
                    results[qid] = ar

    # Ensure every queried feature has a row (even if no formula found or >=1500 Da)
    out_rows = []
    for qid, fid, pol, s, locked in query_specs:
        if qid in results:
            out_rows.append(results[qid])
        else:
            out_rows.append({
                "query_id": qid,
                "feature_id": fid,
                "polarity": pol,
                "spectrum_id": s["spectrum_id"],
                "instrument": s["instrument"],
                "ms_instr_cfg": "orbitrap" if "Orbitrap" in (s["analyzer_type"] or "") else "qtof",
                "precursor_mz": float(s["obs_prec_mz"] if s["obs_prec_mz"] is not None else s["precursor_mz"]),
                "precursor_purity": s["precursor_purity"],
                "adduct_used": locked or ("[M+H]+" if pol == "Pos" else "[M-H]-"),
                "adduct_was_locked": 1 if locked else 0,
                "msbuddy_formula": "",
                "msbuddy_fdr": None,
                "msbuddy_prob": None,
                "msbuddy_ppm_err": None,
                "msbuddy_db_existed": 0,
                "msbuddy_n_candidates": 0,
                "subform_explained_gt5pct": 0,
                "subform_total_gt5pct": 0,
                "subform_closure_frac": None,
                "top3_formulas": "",
            })

    df_msb = pd.DataFrame(out_rows)
    out_pq = TIER3_DIR / "tier3_msbuddy_priority.parquet"
    df_msb.to_parquet(out_pq, index=False)

    prio_only = df_msb[df_msb["query_id"] == df_msb["feature_id"]]
    n_found = int((prio_only["msbuddy_formula"] != "").sum())
    n_fdr10 = int(((prio_only["msbuddy_formula"] != "") & (prio_only["msbuddy_fdr"].fillna(1.0) <= 0.10)).sum())
    n_fdr05 = int(((prio_only["msbuddy_formula"] != "") & (prio_only["msbuddy_fdr"].fillna(1.0) <= 0.05)).sum())
    print(f"  Wrote {out_pq} in {time.time()-t0:.1f}s")
    print(f"  msbuddy Priority (N={len(prio_only)}): formula_assigned={n_found} ({100*n_found/max(1,len(prio_only)):.1f}%) | FDR<=0.10: {n_fdr10} ({100*n_fdr10/max(1,len(prio_only)):.1f}%) | FDR<=0.05: {n_fdr05} ({100*n_fdr05/max(1,len(prio_only)):.1f}%)")
    return df_msb


# =============================================================================
# PHASE 6: NORMAN SLE + LIPID MAPS LMSD EXACT-MASS SUSPECT SCREENING (<=5 ppm)
# =============================================================================
def _pick_col(cols, candidates):
    low = {c.lower().strip(): c for c in cols}
    for cand in candidates:
        if cand.lower() in low:
            return low[cand.lower()]
    for cand in candidates:
        for lc, orig in low.items():
            if cand.lower() in lc:
                return orig
    return None


def load_suspect_databases():
    """Load NORMAN SLE CSVs + LIPID MAPS LMSD from SUSPECTS_DIR into indexed tables."""
    if not SUSPECTS_DIR.exists():
        return None, None, {}

    files = sorted([p for p in SUSPECTS_DIR.iterdir() if p.is_file() and p.suffix.lower() in (".csv", ".tsv", ".sdf", ".gz", ".txt")])
    if not files:
        return None, None, {}

    # Priority weight for plastic/leachable sources
    SOURCE_PRIORITY = {
        "MPLEACH": 1,
        "PLASTCHEM": 2,
        "ECHAPLASTICS": 3,
        "CPPDB_A": 4,
        "CPPDB_B": 5,
        "FCCDB": 6,
        "SUSDAT": 7,
    }

    def infer_source_tag(fname):
        u = fname.upper()
        if "MPLEACH" in u or "S133" in u: return "MPLEACH"
        if "PLASTCHEM" in u or "S119" in u: return "PLASTCHEM"
        if "ECHA" in u or "S47" in u: return "ECHAPLASTICS"
        if "S48" in u or "CPPDB_A" in u or "LISTA" in u or "LIST_A" in u: return "CPPDB_A"
        if "S49" in u or "CPPDB_B" in u or "LISTB" in u or "LIST_B" in u: return "CPPDB_B"
        if "CPPDB" in u: return "CPPDB_A"
        if "FCCDB" in u or "S77" in u: return "FCCDB"
        if "SUSDAT" in u or "S0_" in u or "S0." in u: return "SUSDAT"
        if "LMSD" in u or "LIPID" in u or "STRUCTURES" in u: return "LMSD"
        return Path(fname).stem.upper()

    norman_by_ik = {}  # key (ik14 or ik or name) -> dict
    lmsd_records = []  # list of (mono_mass, lm_id, name, formula, category, main_class, ik)
    src_stats = {}

    has_parsed_lmsd = (SUSPECTS_DIR / "lmsd_parsed.csv").exists()

    for p in files:
        if p.name.endswith(".json") or p.name.startswith("suspects_provenance"):
            continue
        tag = infer_source_tag(p.name)
        if tag == "LMSD" and has_parsed_lmsd and p.name != "lmsd_parsed.csv":
            print(f"  Skipping redundant raw LMSD {p.name} (using pre-parsed lmsd_parsed.csv)")
            continue
        print(f"  Loading suspect DB [{tag}]: {p.name} ({p.stat().st_size/1e6:.2f} MB)")

        if tag == "LMSD" and (p.suffix.lower() == ".sdf" or p.name.lower().endswith(".sdf.gz")):
            cnt = 0
            fh = gzip.open(p, "rb") if p.name.lower().endswith(".gz") else open(p, "rb")
            with fh:
                suppl = Chem.ForwardSDMolSupplier(fh, sanitize=False, removeHs=False)
                for mol in suppl:
                    if mol is None:
                        continue
                    props = mol.GetPropsAsDict()
                    lm_id = str(props.get("LM_ID", "")).strip()
                    name = str(props.get("COMMON_NAME") or props.get("ABBREVIATION") or props.get("SYSTEMATIC_NAME") or props.get("NAME") or "").strip()
                    form = str(props.get("FORMULA", "")).strip()
                    cat = str(props.get("CATEGORY", "")).strip()
                    mcls = str(props.get("MAIN_CLASS", "")).strip()
                    ik = str(props.get("INCHI_KEY", "")).strip()
                    mass = props.get("EXACT_MASS")
                    try:
                        mass_f = float(mass) if mass is not None and str(mass).strip() != "" else None
                    except Exception:
                        mass_f = None
                    if mass_f is None:
                        try:
                            Chem.SanitizeMol(mol)
                            mass_f = float(Descriptors.ExactMolWt(mol))
                        except Exception:
                            continue
                    if mass_f and mass_f > 50.0:
                        lmsd_records.append((mass_f, lm_id, name, form, cat, mcls, ik))
                        cnt += 1
            src_stats[tag] = {"file": p.name, "rows_indexed": cnt}
            continue

        # Delimited CSV / TSV (skip junk Unnamed columns such as S48_CPPDB_A trailing empties)
        sep = "\t" if p.suffix.lower() in (".tsv", ".txt") else ","
        usecols_fn = lambda c: not str(c).startswith("Unnamed:")
        try:
            df = pd.read_csv(p, sep=sep, low_memory=False, dtype=str, usecols=usecols_fn, on_bad_lines="skip")
        except Exception:
            df = pd.read_csv(p, sep=sep, low_memory=False, dtype=str, encoding="latin1", usecols=usecols_fn, on_bad_lines="skip")
        if len(df.columns) <= 1 and sep == ",":
            df = pd.read_csv(p, sep=";", low_memory=False, dtype=str, encoding="latin1", on_bad_lines="skip")

        c_name = _pick_col(df.columns, ["PREFERRED_NAME", "Pubchem_Name", "Compound_Name", "Name", "NAME", "Substance name", "COMMON_NAME", "ABBREVIATION", "IUPAC_name", "IUPAC_NAME", "DTXSID"])
        c_smi = _pick_col(df.columns, ["MS_Ready_SMILES", "MS_READY_SMILES", "SMILES_MSReady", "StdSMILES", "SMILES", "smiles", "Canonical_SMILES"])
        c_ik = _pick_col(df.columns, ["MS_Ready_StdInChIKey", "MS_Ready_InChIKey", "StdInChIKey", "INCHIKEY_MSReady", "InChIKey", "INCHIKEY", "inchikey", "INCHI_KEY"])
        c_mass = _pick_col(df.columns, ["Monoiso_Mass", "Monoisotopic_Mass", "MONOISOTOPIC_MASS", "MonoisoMass", "exact_mass", "EXACT_MASS", "MS_Ready_Monoiso_Mass", "MonoisotopicMass", "MOLECULAR_MASS"])
        c_form = _pick_col(df.columns, ["Molecular_Formula", "MOLECULAR_FORMULA", "MolecularFormula", "Formula", "formula", "FORMULA", "MS_Ready_Formula"])
        c_id = _pick_col(df.columns, ["lm_id", "LM_ID", "Norman_SusDat_ID", "Plastchem_ID", "CompTox_DTXSID", "DTXSID", "CASRN", "CAS_RN", "CAS", "PubChem_CID", "PubChem_cid"])
        c_cat = _pick_col(df.columns, ["category", "CATEGORY", "main_class", "MAIN_CLASS", "Harmonized_functions", "Other function in plastic", "Use"])

        cnt = 0
        if tag == "LMSD":
            for _, r in df.iterrows():
                m_raw = r[c_mass] if c_mass else None
                try:
                    mass_f = float(m_raw) if pd.notna(m_raw) and str(m_raw).strip() not in ("", "NA", "nan") else None
                except Exception:
                    mass_f = None
                if mass_f is None and c_smi and pd.notna(r[c_smi]):
                    mol = Chem.MolFromSmiles(str(r[c_smi]).strip())
                    if mol:
                        mass_f = float(Descriptors.ExactMolWt(mol))
                if not mass_f or mass_f <= 50.0:
                    continue
                lmsd_records.append((
                    mass_f,
                    str(r[c_id]).strip() if c_id and pd.notna(r[c_id]) else "",
                    str(r[c_name]).strip() if c_name and pd.notna(r[c_name]) else "",
                    str(r[c_form]).strip() if c_form and pd.notna(r[c_form]) else "",
                    str(r[c_cat]).strip() if c_cat and pd.notna(r[c_cat]) else "",
                    "",
                    str(r[c_ik]).strip() if c_ik and pd.notna(r[c_ik]) else "",
                ))
                cnt += 1
            src_stats[tag] = {"file": p.name, "rows_indexed": cnt}
            continue

        # NORMAN SLE plastic/chemical database
        for _, r in df.iterrows():
            smi = str(r[c_smi]).strip() if c_smi and pd.notna(r[c_smi]) else ""
            if smi.lower() in ("nan", "na", "none", "null", "-"):
                smi = ""
            ik = str(r[c_ik]).strip() if c_ik and pd.notna(r[c_ik]) else ""
            if ik.lower() in ("nan", "na", "none", "null", "-"):
                ik = ""
            name = str(r[c_name]).strip() if c_name and pd.notna(r[c_name]) else ""
            if name.lower() in ("nan", "na", "none", "null"):
                name = ""
            form = str(r[c_form]).strip() if c_form and pd.notna(r[c_form]) else ""
            if form.lower() in ("nan", "na", "none", "null"):
                form = ""
            cid_val = str(r[c_id]).strip() if c_id and pd.notna(r[c_id]) else ""

            mass_f = None
            if c_mass and pd.notna(r[c_mass]):
                try:
                    s_m = str(r[c_mass]).strip()
                    if s_m and s_m.lower() not in ("nan", "na", "none", "null"):
                        mass_f = float(s_m)
                except Exception:
                    mass_f = None
            if mass_f is None and smi:
                mol = Chem.MolFromSmiles(smi)
                if mol is not None:
                    mass_f = float(Descriptors.ExactMolWt(mol))
                    if not form:
                        form = rdMolDescriptors.CalcMolFormula(mol)
            if mass_f is None or mass_f < 50.0 or mass_f > 2000.0:
                continue

            # Deduplicate by InChIKey (or SMILES/name fallback)
            key = ik if ik else (smi if smi else f"{name}_{round(mass_f, 4)}")
            pri = SOURCE_PRIORITY.get(tag, 9)
            rec = norman_by_ik.get(key)
            if rec is None:
                norman_by_ik[key] = {
                    "mono_mass": mass_f,
                    "name": name or cid_val or key,
                    "formula": form,
                    "smiles": smi,
                    "inchikey": ik,
                    "ext_id": cid_val,
                    "sources": {tag},
                    "best_pri": pri,
                }
            else:
                rec["sources"].add(tag)
                if pri < rec["best_pri"]:
                    rec["best_pri"] = pri
                    if name:
                        rec["name"] = name
                if not rec["smiles"] and smi:
                    rec["smiles"] = smi
                if not rec["formula"] and form:
                    rec["formula"] = form
                if not rec["inchikey"] and ik:
                    rec["inchikey"] = ik
            cnt += 1
        src_stats[tag] = {"file": p.name, "rows_indexed": cnt}

    norman_list = sorted(norman_by_ik.values(), key=lambda x: x["mono_mass"])
    lmsd_records.sort(key=lambda x: x[0])
    print(f"  Indexed NORMAN unique records: {len(norman_list)} | LMSD records: {len(lmsd_records)}")
    return norman_list, lmsd_records, src_stats


def run_suspect_screening_phase(data, df_adg=None, df_msb=None, df_kmd_si=None):
    print("\n=== PHASE 6: NORMAN SLE + LIPID MAPS LMSD EXACT-MASS SUSPECT SCREENING (<=5 ppm) ===")
    norman_list, lmsd_records, src_stats = load_suspect_databases()
    if norman_list is None:
        print("  [SKIP] Suspect databases not present yet under", SUSPECTS_DIR)
        return None, None, None

    pms2_unann = data["pms2_unann"]
    norman_masses = [x["mono_mass"] for x in norman_list]
    lmsd_masses = [x[0] for x in lmsd_records]

    # Load adduct locks & msbuddy formulas
    adduct_lock = {}
    if df_adg is None and (TIER3_DIR / "v030_adduct_groups.csv").exists():
        df_adg = pd.read_csv(TIER3_DIR / "v030_adduct_groups.csv")
    if df_adg is not None and len(df_adg):
        for _, r in df_adg.iterrows():
            if r["confidence_flag"] == "HIGH_MULTI_ADDUCT_LOCK" and not str(r["inferred_adduct"]).startswith("[2M"):
                adduct_lock[r["feature_id"]] = (str(r["inferred_adduct"]), float(r["inferred_neutral_mass"]))

    msb_form_map = {}
    if df_msb is None and (TIER3_DIR / "tier3_msbuddy_priority.parquet").exists():
        df_msb = pd.read_parquet(TIER3_DIR / "tier3_msbuddy_priority.parquet")
    if df_msb is not None and len(df_msb):
        for _, r in df_msb.iterrows():
            if r["query_id"] == r["feature_id"] and str(r["msbuddy_formula"]).strip():
                msb_form_map[r["feature_id"]] = (str(r["msbuddy_formula"]).strip(), str(r["adduct_used"]).strip())

    si_form_map = {}
    if df_kmd_si is None and (TIER3_DIR / "tier3_kmd_si_motifs_6434.parquet").exists():
        df_kmd_si = pd.read_parquet(TIER3_DIR / "tier3_kmd_si_motifs_6434.parquet")
    if df_kmd_si is not None and len(df_kmd_si):
        for _, r in df_kmd_si.iterrows():
            if str(r["si_engine_formula"]).strip():
                si_form_map[r["feature_id"]] = (str(r["si_engine_formula"]).strip(), str(r["si_engine_adduct"]).strip())

    def norm_formula(s):
        return re.sub(r"\s+", "", str(s or "")).strip()

    PLASTIC_CORE_SRCS = {"MPLEACH", "PLASTCHEM", "ECHAPLASTICS", "CPPDB_A", "CPPDB_B", "FCCDB"}

    rows = []
    n_norman_hit = 0
    n_plastic_core_hit = 0
    n_lmsd_hit = 0

    for f in pms2_unann:
        fid = f["feature_id"]
        pol = f["polarity"]
        mz = float(f["canonical_mz"])
        locked = adduct_lock.get(fid)
        msb_f, msb_ad = msb_form_map.get(fid, ("", ""))
        si_f, si_ad = si_form_map.get(fid, ("", ""))
        target_formula = norm_formula(si_f or msb_f)

        # Candidate neutral masses to query (<=5 ppm)
        if locked is not None:
            ad_list = [(locked[0], locked[1])]
        elif pol == "Pos":
            ad_list = [
                ("[M+H]+", mz - M_PROTON),
                ("[M+NH4]+", mz - M_NH4_ION),
                ("[M+Na]+", mz - M_NA_ION),
            ]
        else:
            ad_list = [
                ("[M-H]-", mz + M_PROTON),
                ("[M+FA-H]-", mz + M_PROTON - M_FA),
            ]

        # 1. NORMAN SLE query
        norman_hits = []
        for ad_name, m_neut in ad_list:
            if m_neut < 50.0:
                continue
            tol = m_neut * 5e-6
            lo = bisect.bisect_left(norman_masses, m_neut - tol)
            hi = bisect.bisect_right(norman_masses, m_neut + tol)
            for idx in range(lo, hi):
                rec = norman_list[idx]
                ppm = (m_neut - rec["mono_mass"]) / rec["mono_mass"] * 1e6
                f_match = 1 if (target_formula and norm_formula(rec["formula"]) == target_formula) else 0
                in_plastic = 1 if bool(rec["sources"] & PLASTIC_CORE_SRCS) else 0
                ad_pri = 0 if ad_name in ("[M+H]+", "[M-H]-") else (1 if ad_name in ("[M+NH4]+", "[M+FA-H]-") else 2)
                norman_hits.append((
                    -f_match,
                    -in_plastic,
                    rec["best_pri"],
                    ad_pri,
                    abs(ppm),
                    rec,
                    ad_name,
                    ppm,
                ))
        norman_hits.sort(key=lambda x: x[:5])

        # Deduplicate top hits by InChIKey14
        top_norman = []
        seen_ik14 = set()
        for h in norman_hits:
            rec = h[5]
            ik14 = (rec["inchikey"][:14] if rec["inchikey"] else rec["name"][:25])
            if ik14 in seen_ik14:
                continue
            seen_ik14.add(ik14)
            top_norman.append(h)
            if len(top_norman) >= 5:
                break

        # 2. LIPID MAPS LMSD safety query (always check H, NH4, Na, -H2O+H for Pos; -H, +FA-H for Neg!)
        lmsd_ad_list = (
            [("[M+H]+", mz - M_PROTON), ("[M+NH4]+", mz - M_NH4_ION), ("[M+Na]+", mz - M_NA_ION), ("[M-H2O+H]+", mz - M_PROTON + M_H2O)]
            if pol == "Pos"
            else [("[M-H]-", mz + M_PROTON), ("[M+FA-H]-", mz + M_PROTON - M_FA)]
        )
        lmsd_hits = []
        for ad_name, m_neut in lmsd_ad_list:
            if m_neut < 100.0:
                continue
            tol = m_neut * 5e-6
            lo = bisect.bisect_left(lmsd_masses, m_neut - tol)
            hi = bisect.bisect_right(lmsd_masses, m_neut + tol)
            for idx in range(lo, hi):
                lrec = lmsd_records[idx]
                ppm = (m_neut - lrec[0]) / lrec[0] * 1e6
                f_match = 1 if (target_formula and norm_formula(lrec[3]) == target_formula) else 0
                lmsd_hits.append((-f_match, abs(ppm), lrec, ad_name, ppm))
        lmsd_hits.sort(key=lambda x: x[:2])

        best_n = top_norman[0] if top_norman else None
        best_l = lmsd_hits[0] if lmsd_hits else None

        has_n = best_n is not None
        has_pc = any(bool(h[5]["sources"] & PLASTIC_CORE_SRCS) for h in norman_hits)
        has_l = best_l is not None
        if has_n: n_norman_hit += 1
        if has_pc: n_plastic_core_hit += 1
        if has_l: n_lmsd_hit += 1

        rows.append({
            "feature_id": fid,
            "polarity": pol,
            "canonical_mz": mz,
            "quality_grade": f["quality_grade"],
            "is_cross_container": f["is_cross_container"],
            "n_norman_hits_5ppm": len(norman_hits),
            "in_plastic_core_db": 1 if has_pc else 0,
            "norman_top1_name": best_n[5]["name"] if best_n else "",
            "norman_top1_formula": best_n[5]["formula"] if best_n else "",
            "norman_top1_smiles": best_n[5]["smiles"] if best_n else "",
            "norman_top1_inchikey": best_n[5]["inchikey"] if best_n else "",
            "norman_top1_sources": ";".join(sorted(best_n[5]["sources"])) if best_n else "",
            "norman_top1_adduct": best_n[6] if best_n else "",
            "norman_top1_ppm": round(best_n[7], 2) if best_n else None,
            "norman_top1_formula_agreed": 1 if (best_n and best_n[0] == -1) else 0,
            "norman_top3_summary": " | ".join(
                f"{h[5]['name']} [{h[5]['formula']}, {h[6]}, {h[7]:+.1f}ppm, {','.join(sorted(h[5]['sources']))}]"
                for h in top_norman[:3]
            ),
            "lmsd_hit_flag": 1 if has_l else 0,
            "n_lmsd_hits_5ppm": len(lmsd_hits),
            "lmsd_top1_id": best_l[2][1] if best_l else "",
            "lmsd_top1_name": best_l[2][2] if best_l else "",
            "lmsd_top1_formula": best_l[2][3] if best_l else "",
            "lmsd_top1_category": best_l[2][4] if best_l else "",
            "lmsd_top1_adduct": best_l[3] if best_l else "",
            "lmsd_top1_ppm": round(best_l[4], 2) if best_l else None,
        })

    df_susp = pd.DataFrame(rows)
    out_pq = TIER3_DIR / "tier3_suspects_norman_lmsd_6434.parquet"
    df_susp.to_parquet(out_pq, index=False)

    prio_ids = {f["feature_id"] for f in data["prio_unann"]}
    df_sp = df_susp[df_susp["feature_id"].isin(prio_ids)]
    susp_summary = {
        "source_db_stats": src_stats,
        "all_unann_6434": {
            "total": len(df_susp),
            "norman_any_5ppm": n_norman_hit,
            "plastic_core_5ppm": n_plastic_core_hit,
            "lmsd_safety_hit_5ppm": n_lmsd_hit,
        },
        "priority_unann_1804": {
            "total": len(df_sp),
            "norman_any_5ppm": int((df_sp["n_norman_hits_5ppm"] > 0).sum()),
            "plastic_core_5ppm": int((df_sp["in_plastic_core_db"] == 1).sum()),
            "norman_formula_agreed": int((df_sp["norman_top1_formula_agreed"] == 1).sum()),
            "lmsd_safety_hit_5ppm": int((df_sp["lmsd_hit_flag"] == 1).sum()),
        },
    }
    with open(TIER3_DIR / "tier3_suspects_summary.json", "w", encoding="utf-8") as fh:
        json.dump(susp_summary, fh, indent=2)

    print(f"  Wrote {out_pq}")
    print(f"  Priority 1804 hits: NORMAN_any={susp_summary['priority_unann_1804']['norman_any_5ppm']} | PlasticCore={susp_summary['priority_unann_1804']['plastic_core_5ppm']} | FormulaAgreed={susp_summary['priority_unann_1804']['norman_formula_agreed']} | LMSD_safety={susp_summary['priority_unann_1804']['lmsd_safety_hit_5ppm']}")
    return df_susp, norman_list, src_stats


# =============================================================================
# PHASE 7: IDF-WEIGHTED MOD-COS + TOP-K=10 + LOUVAIN HUBS & EVIDENCE PACKETS
# =============================================================================
def run_hubs_phase(data):
    print("\n=== PHASE 7: IDF-WEIGHTED MOD-COS + TOP-K=10 + LOUVAIN (res=1.2) HUBS & EVIDENCE PACKETS ===")
    t0 = time.time()
    prio_unann = data["prio_unann"]
    feat_by_id = data["feat_by_id"]
    usable_specs_by_f = data["usable_specs_by_f"]

    # Build representative spectra vectors (matching Step 3A primary-rep selection)
    prio_vecs = {}
    prio_raw_top = {}
    for f in prio_unann:
        fid = f["feature_id"]
        sl = usable_specs_by_f.get(fid, [])
        if not sl:
            continue
        sl_s = sorted(
            sl,
            key=lambda s: (
                -(s["is_primary_representative"] or 0),
                0 if s["quality_tier"] == "A_High" else 1,
                -(s["n_non_prec_gt5pct"] or 0),
                -(s["n_peaks"] or 0),
            ),
        )
        s = sl_s[0]
        prio_vecs[fid] = (f["polarity"], float(f["canonical_mz"]), float(f["canonical_rt_dionex_min"] or 0.0), prep_vec(s["peaks"], float(s["precursor_mz"]), True, 50.0), s["spectrum_id"])
        prio_raw_top[fid] = sorted([(m, i) for m, i in s["peaks"] if i >= 5.0 and abs(m - float(s["precursor_mz"])) > 0.5], key=lambda x: -x[1])[:8]

    fids = list(prio_vecs.keys())
    N_all = len(fids)

    # IDF weighting
    df_bin = Counter()
    for fid in fids:
        seen = set()
        for m, _ in prio_vecs[fid][3]:
            b = int(round(m / 0.02))
            if b not in seen:
                df_bin[b] += 1
                seen.add(b)

    idf_vecs = {}
    for fid in fids:
        pol, pmz, rt, vec, sid = prio_vecs[fid]
        v2 = [(m, w * math.log(1.0 + N_all / (1.0 + df_bin[int(round(m / 0.02))]))) for m, w in vec]
        nrm = math.sqrt(sum(w * w for _, w in v2))
        v2 = [(m, w / nrm) for m, w in v2] if nrm > 0 else []
        idf_vecs[fid] = (pol, pmz, rt, v2, sid)

    by_pol = defaultdict(list)
    for fid in fids:
        by_pol[idf_vecs[fid][0]].append(fid)

    edges = []
    for pol, pfids in by_pol.items():
        N = len(pfids)
        rows_pk, cols_pk, data_pk = [], [], []
        rows_nl, cols_nl, data_nl = [], [], []
        for i, fid in enumerate(pfids):
            _, pmz, _, vec, _ = idf_vecs[fid]
            pk_map, nl_map = {}, {}
            for m, w in vec:
                b = int(round(m / 0.02))
                for bb in (b - 1, b, b + 1):
                    if bb >= 0 and w > pk_map.get(bb, 0.0):
                        pk_map[bb] = w
                nl = pmz - m
                if nl > 0.5:
                    nb = int(round(nl / 0.02))
                    for nbb in (nb - 1, nb, nb + 1):
                        if nbb >= 0 and w > nl_map.get(nbb, 0.0):
                            nl_map[nbb] = w
            for bb, w in pk_map.items():
                rows_pk.append(i); cols_pk.append(bb); data_pk.append(w)
            for nbb, w in nl_map.items():
                rows_nl.append(i); cols_nl.append(nbb); data_nl.append(w)
        max_col = max(max(cols_pk, default=0), max(cols_nl, default=0)) + 1
        X_pk = csr_matrix((data_pk, (rows_pk, cols_pk)), shape=(N, max_col), dtype=np.float32)
        X_nl = csr_matrix((data_nl, (rows_nl, cols_nl)), shape=(N, max_col), dtype=np.float32)
        S_ub = (X_pk @ X_pk.T).toarray() + (X_nl @ X_nl.T).toarray()
        ii, jj = np.where(np.triu(S_ub, k=1) >= 0.65)
        for a, b in zip(ii.tolist(), jj.tolist()):
            fa, fb = pfids[a], pfids[b]
            _, pmza, _, va, _ = idf_vecs[fa]
            _, pmzb, _, vb, _ = idf_vecs[fb]
            ec, em = exact_cos(va, vb, 0.02)
            if ec >= 0.65 and em >= 2:
                edges.append((fa, fb, ec, em, "exact"))
            else:
                mc, mm = mod_cos(va, pmza, vb, pmzb, 0.02)
                if mc >= 0.65 and mm >= 3:
                    edges.append((fa, fb, mc, mm, "mod"))

    # Top-K=10 mutual pruning
    adj = defaultdict(list)
    for u, v, w, _, _ in edges:
        adj[u].append((w, v))
        adj[v].append((w, u))
    top_sets = {}
    for u, lst in adj.items():
        lst.sort(reverse=True)
        top_sets[u] = {v for _, v in lst[:10]}
    pruned = [(u, v, w) for u, v, w, _, _ in edges if v in top_sets[u] and u in top_sets[v]]

    G = nx.Graph()
    G.add_nodes_from(fids)
    for u, v, w in pruned:
        G.add_edge(u, v, weight=w)
    comms = sorted([list(c) for c in nx.community.louvain_communities(G, weight="weight", resolution=1.2, seed=42)], key=lambda x: -len(x))

    # Load all available Tier 3 evidence tables to assemble unified Evidence Packets!
    adg_map = {}
    if (TIER3_DIR / "v030_adduct_groups.csv").exists():
        for _, r in pd.read_csv(TIER3_DIR / "v030_adduct_groups.csv").iterrows():
            adg_map[r["feature_id"]] = dict(r)
    bleed_map = {}
    if (TIER3_DIR / "v030_continuous_eluters.csv").exists():
        for _, r in pd.read_csv(TIER3_DIR / "v030_continuous_eluters.csv").iterrows():
            bleed_map[r["feature_id"]] = dict(r)
    kmd_map = {}
    if (TIER3_DIR / "tier3_kmd_si_motifs_6434.parquet").exists():
        for _, r in pd.read_parquet(TIER3_DIR / "tier3_kmd_si_motifs_6434.parquet").iterrows():
            kmd_map[r["feature_id"]] = dict(r)
    msb_map = {}
    if (TIER3_DIR / "tier3_msbuddy_priority.parquet").exists():
        for _, r in pd.read_parquet(TIER3_DIR / "tier3_msbuddy_priority.parquet").iterrows():
            if r["query_id"] == r["feature_id"]:
                msb_map[r["feature_id"]] = dict(r)
    susp_map = {}
    if (TIER3_DIR / "tier3_suspects_norman_lmsd_6434.parquet").exists():
        for _, r in pd.read_parquet(TIER3_DIR / "tier3_suspects_norman_lmsd_6434.parquet").iterrows():
            susp_map[r["feature_id"]] = dict(r)

    fid_to_hub = {}
    top50_hubs = []
    for rank, comp in enumerate(comms, 1):
        hub_id = f"HUB_{rank:03d}" if len(comp) >= 2 else f"SINGLETON_{rank:04d}"
        # Rank representative: most containers, Grade A, highest degree in hub
        rep = sorted(
            comp,
            key=lambda u: (
                -feat_by_id[u]["n_containers"],
                0 if feat_by_id[u]["quality_grade"] == "A" else 1,
                -G.degree(u),
                feat_by_id[u]["canonical_mz"],
            ),
        )[0]
        for u in comp:
            fid_to_hub[u] = (hub_id, rank, len(comp), rep, G.degree(u))

        if rank <= 50 and len(comp) >= 2:
            mzs = [feat_by_id[u]["canonical_mz"] for u in comp]
            rts = [feat_by_id[u]["canonical_rt_dionex_min"] for u in comp if feat_by_id[u]["canonical_rt_dionex_min"] is not None]
            conts = Counter()
            mot_c = Counter()
            frag_c = Counter()
            frag_exact = defaultdict(list)
            for u in comp:
                for c in (feat_by_id[u]["containers_list"] or "").split(";"):
                    if c: conts[c] += 1
                km = kmd_map.get(u, {})
                for m_tag in str(km.get("motifs", "")).split(";"):
                    if m_tag: mot_c[m_tag] += 1
                seen_f = set()
                for m, _ in prio_raw_top.get(u, []):
                    b = round(m, 2)
                    if b not in seen_f:
                        frag_c[b] += 1; frag_exact[b].append(m); seen_f.add(b)
            top_frags = [[round(sum(frag_exact[b]) / len(frag_exact[b]), 4), cnt] for b, cnt in frag_c.most_common(6)]
            smzs = sorted(mzs)
            d_c = Counter()
            for i in range(len(smzs)):
                for j in range(i + 1, min(i + 12, len(smzs))):
                    d = smzs[j] - smzs[i]
                    if 13.5 <= d <= 75.0:
                        d_c[round(d, 2)] += 1
            rf = feat_by_id[rep]
            top50_hubs.append({
                "hub_id": hub_id,
                "rank": rank,
                "size": len(comp),
                "n_cross_container": sum(1 for u in comp if feat_by_id[u]["is_cross_container"] == 1),
                "n_grade_A": sum(1 for u in comp if feat_by_id[u]["quality_grade"] == "A"),
                "polarity": rf["polarity"],
                "mz_min": round(min(mzs), 4),
                "mz_max": round(max(mzs), 4),
                "rt_min": round(min(rts), 2) if rts else None,
                "rt_max": round(max(rts), 2) if rts else None,
                "rep_feature_id": rep,
                "rep_mz": rf["canonical_mz"],
                "rep_rt": rf["canonical_rt_dionex_min"],
                "rep_grade": rf["quality_grade"],
                "rep_containers": rf["containers_list"],
                "containers_counts": dict(conts),
                "top_shared_fragments": top_frags,
                "top_mass_deltas": [[k, v] for k, v in d_c.most_common(5)],
                "top_motifs": [[k, v] for k, v in mot_c.most_common(4)],
                "n_msbuddy_fdr10": sum(1 for u in comp if msb_map.get(u, {}).get("msbuddy_formula") and (msb_map[u].get("msbuddy_fdr") or 1.0) <= 0.10),
                "n_plastic_core_suspect": sum(1 for u in comp if susp_map.get(u, {}).get("in_plastic_core_db") == 1),
                "n_lmsd_safety_flag": sum(1 for u in comp if susp_map.get(u, {}).get("lmsd_hit_flag") == 1),
                "member_feature_ids": sorted(comp),
            })

    packet_rows = []
    for f in prio_unann:
        fid = f["feature_id"]
        hub_id, h_rank, h_size, h_rep, h_deg = fid_to_hub.get(fid, ("UNCLUSTERED", 9999, 1, fid, 0))
        adg = adg_map.get(fid, {})
        bl = bleed_map.get(fid, {})
        km = kmd_map.get(fid, {})
        ms = msb_map.get(fid, {})
        sp = susp_map.get(fid, {})
        top6 = [[round(m, 4), round(i, 1)] for m, i in prio_raw_top.get(fid, [])[:6]]
        packet_rows.append({
            "feature_id": fid,
            "compound_id": f["compound_id"],
            "polarity": f["polarity"],
            "canonical_mz": f["canonical_mz"],
            "canonical_rt_dionex_min": f["canonical_rt_dionex_min"],
            "quality_grade": f["quality_grade"],
            "library_role": f["library_role"],
            "is_cross_container": f["is_cross_container"],
            "containers_list": f["containers_list"],
            "n_containers": f["n_containers"],
            "hub_id": hub_id,
            "hub_rank": h_rank,
            "hub_size": h_size,
            "hub_rep_feature_id": h_rep,
            "hub_degree": h_deg,
            "elution_profile": bl.get("elution_profile", "chromatographic_peak"),
            "bleed_cluster_id": bl.get("bleed_cluster_id", ""),
            "adduct_group_id": adg.get("proposed_group_id", ""),
            "inferred_neutral_mass": adg.get("inferred_neutral_mass", None),
            "inferred_adduct": adg.get("inferred_adduct", ""),
            "adduct_confidence": adg.get("confidence_flag", ""),
            "best_spec_id": km.get("best_spec_id", ""),
            "best_spec_purity": km.get("best_spec_purity", None),
            "top6_ms2_peaks_json": json.dumps(top6),
            "motifs": km.get("motifs", ""),
            "kmd_chains": km.get("kmd_chains", ""),
            "si_engine_match_name": km.get("si_engine_match_name", ""),
            "si_engine_formula": km.get("si_engine_formula", ""),
            "si_engine_ppm": km.get("si_engine_ppm", None),
            "msbuddy_formula": ms.get("msbuddy_formula", ""),
            "msbuddy_adduct": ms.get("adduct_used", ""),
            "msbuddy_fdr": ms.get("msbuddy_fdr", None),
            "msbuddy_ppm_err": ms.get("msbuddy_ppm_err", None),
            "subform_closure_frac": ms.get("subform_closure_frac", None),
            "in_plastic_core_db": sp.get("in_plastic_core_db", 0),
            "norman_top1_name": sp.get("norman_top1_name", ""),
            "norman_top1_formula": sp.get("norman_top1_formula", ""),
            "norman_top1_smiles": sp.get("norman_top1_smiles", ""),
            "norman_top1_inchikey": sp.get("norman_top1_inchikey", ""),
            "norman_top1_sources": sp.get("norman_top1_sources", ""),
            "norman_top1_ppm": sp.get("norman_top1_ppm", None),
            "norman_top1_formula_agreed": sp.get("norman_top1_formula_agreed", 0),
            "norman_top3_summary": sp.get("norman_top3_summary", ""),
            "lmsd_hit_flag": sp.get("lmsd_hit_flag", 0),
            "lmsd_top1_id": sp.get("lmsd_top1_id", ""),
            "lmsd_top1_name": sp.get("lmsd_top1_name", ""),
            "lmsd_top1_category": sp.get("lmsd_top1_category", ""),
        })

    df_pkts = pd.DataFrame(packet_rows)
    out_pq = TIER3_DIR / "priority_hubs_and_evidence_packets.parquet"
    df_pkts.to_parquet(out_pq, index=False)

    multi = [c for c in comms if len(c) >= 2]
    hub_summary = {
        "n_priority_nodes": N_all,
        "n_total_clusters": len(comms),
        "n_multi_member_hubs": len(multi),
        "n_in_multi_member_hubs": sum(len(c) for c in multi),
        "n_singletons": sum(1 for c in comms if len(c) == 1),
        "compression_ratio_overall": round(N_all / max(1, len(comms)), 2),
        "top15_coverage_n": sum(len(c) for c in comms[:15]),
        "top50_coverage_n": sum(len(c) for c in comms[:50]),
        "top50_hubs": top50_hubs,
    }
    with open(TIER3_DIR / "top50_hubs_summary.json", "w", encoding="utf-8") as fh:
        json.dump(hub_summary, fh, indent=2)

    print(f"  Wrote {out_pq} & top50_hubs_summary.json in {time.time()-t0:.1f}s")
    print(f"  Hubs: {N_all} -> {len(comms)} clusters ({len(multi)} hubs covering {hub_summary['n_in_multi_member_hubs']} [{100*hub_summary['n_in_multi_member_hubs']/N_all:.1f}%]; Top50={hub_summary['top50_coverage_n']} [{100*hub_summary['top50_coverage_n']/N_all:.1f}%])")
    return df_pkts, hub_summary


# =============================================================================
# PHASE 8: SIRIUS 6.6.4 INPUT PACKAGE (MGF + CUSTOM PLASTIC TSV + VERIFIED PS1)
# =============================================================================
def find_sirius_exe():
    if not SIRIUS_TOOLS_DIR.exists():
        return None
    for p in SIRIUS_TOOLS_DIR.rglob("sirius.exe"):
        return p
    return None


def probe_sirius_cli(sirius_exe: Path):
    """Query actual SIRIUS 6.6.4 CLI --help text so every PS1 flag is 100% live-verified."""
    info = {"sirius_exe": str(sirius_exe), "version": "", "help_snippets": {}}
    for key, args in [
        ("version", ["--version"]),
        ("root", ["--help"]),
        ("login", ["login", "--help"]),
        ("custom_db", ["custom-db", "--help"]),
        ("formula", ["formula", "--help"]),
        ("zodiac", ["zodiac", "--help"]),
        ("fingerprints", ["fingerprints", "--help"]),
        ("structures", ["structures", "--help"]),
        ("canopus", ["canopus", "--help"]),
        ("write_summaries", ["write-summaries", "--help"]),
    ]:
        try:
            proc = subprocess.run([str(sirius_exe)] + args, capture_output=True, text=True, timeout=25)
            txt = (proc.stdout or "") + ("\n" + proc.stderr if proc.stderr else "")
            if key == "version":
                info["version"] = txt.strip()
            else:
                info["help_snippets"][key] = txt[:2500]
        except Exception as e:
            info["help_snippets"][key] = f"ERROR: {e}"
    return info


def run_sirius_prep_phase(data, norman_list=None):
    print("\n=== PHASE 8: SIRIUS 6.6.4 INPUT PACKAGE (MGF + CUSTOM PLASTIC TSV + PS1) ===")
    SIRIUS_DIR.mkdir(parents=True, exist_ok=True)
    prio_unann = data["prio_unann"]
    usable_specs_by_f = data["usable_specs_by_f"]
    all_specs_by_id = {s["spectrum_id"]: s for s in data["all_specs"]}

    # Load HIGH adduct locks for SIRIUS ADDUCT header
    adduct_lock = {}
    if (TIER3_DIR / "v030_adduct_groups.csv").exists():
        for _, r in pd.read_csv(TIER3_DIR / "v030_adduct_groups.csv").iterrows():
            if r["confidence_flag"] == "HIGH_MULTI_ADDUCT_LOCK" and not str(r["inferred_adduct"]).startswith("[2M"):
                adduct_lock[r["feature_id"]] = str(r["inferred_adduct"])

    # 8A. Export v030_priority_for_sirius.mgf (<850 Da priority unann + LCAT_MC_POS_0010 split slices + LCAT_E_POS_0491)
    mgf_path = SIRIUS_DIR / "v030_priority_for_sirius.mgf"
    scan_num = 0
    n_features_exported = 0
    n_blocks_exported = 0
    n_locked_adducts = 0
    exported_fids = []

    def write_mgf_block(fh, feature_id, spec, pol, locked_adduct=""):
        nonlocal scan_num, n_blocks_exported
        pks = [(float(m), float(i)) for m, i in spec["peaks"] if i is not None and m is not None and float(i) > 0.0]
        pmz = float(spec["obs_prec_mz"] if spec["obs_prec_mz"] is not None else spec["precursor_mz"])
        # Strict sanitization: <= prec+2.0 Da, sorted ascending, finite
        pks = sorted([(m, i) for m, i in pks if math.isfinite(m) and math.isfinite(i) and m <= pmz + 2.0 and m >= 40.0])
        if len(pks) < 2:
            return False
        scan_num += 1
        n_blocks_exported += 1
        rt_sec = float(spec["dionex_rt_min"] if spec["dionex_rt_min"] is not None else (spec["obs_rt_min"] or 0.0)) * 60.0
        chg = "1+" if pol == "Pos" else "1-"
        fh.write("BEGIN IONS\n")
        fh.write(f"TITLE={feature_id}__{spec['spectrum_id']}\n")
        fh.write(f"FEATURE_ID={feature_id}\n")
        fh.write(f"SCANS={scan_num}\n")
        fh.write(f"PEPMASS={pmz:.6f}\n")
        fh.write(f"CHARGE={chg}\n")
        fh.write(f"RTINSECONDS={rt_sec:.2f}\n")
        fh.write("MSLEVEL=2\n")
        if locked_adduct:
            # Map to exact SIRIUS 6.6.4 adduct notation ([M+NH3+H]+, [M+CH2O2-H]-)
            sirius_ad_map = {
                "[M+NH4]+": "[M+NH3+H]+",
                "[M+FA-H]-": "[M+CH2O2-H]-",
            }
            fh.write(f"ADDUCT={sirius_ad_map.get(locked_adduct, locked_adduct)}\n")
        fh.write(f"SPECTRUM_ID={spec['spectrum_id']}\n")
        fh.write(f"INSTRUMENT={spec['instrument']}\n")
        fh.write(f"COLLISION_ENERGY={spec['collision_energy']}\n")
        for m, i in pks:
            fh.write(f"{m:.6f} {i:.4f}\n")
        fh.write("END IONS\n\n")
        return True

    with open(mgf_path, "w", encoding="utf-8", newline="\n") as fh:
        for f in sorted(prio_unann, key=lambda x: (x["polarity"], x["canonical_mz"], x["feature_id"])):
            fid = f["feature_id"]
            if float(f["canonical_mz"]) >= 850.0:
                continue
            if fid == "LCAT_MC_POS_0010":
                # Export as two clean split slices below instead of bridged pair
                continue
            sl = usable_specs_by_f.get(fid, [])
            if not sl:
                continue
            # Prefer conflict-free Orbitrap spectra if available (5 ppm mass accuracy); else Q-TOF
            clean_sl = [s for s in sl if not s["ms2_conflict_flag"]]
            if not clean_sl:
                clean_sl = sl
            orb_sl = [s for s in clean_sl if "Orbitrap" in (s["analyzer_type"] or "")]
            use_sl = orb_sl if orb_sl else clean_sl
            # Pick up to 3 highest-purity distinct-CE spectra (avoiding duplicate CEs)
            use_sl = sorted(
                use_sl,
                key=lambda s: (
                    0 if s["quality_tier"] == "A_High" else 1,
                    -(float(s["precursor_purity"]) if s["precursor_purity"] is not None else 0.5),
                    -(s["n_non_prec_gt5pct"] or 0),
                ),
            )
            picked = []
            seen_ce = set()
            for s in use_sl:
                k = (s["instrument"], s["collision_energy"])
                if k in seen_ce:
                    continue
                seen_ce.add(k)
                picked.append(s)
                if len(picked) >= 3:
                    break
            locked = adduct_lock.get(fid, "")
            wrote_any = False
            for s in picked:
                if write_mgf_block(fh, fid, s, f["polarity"], locked):
                    wrote_any = True
            if wrote_any:
                n_features_exported += 1
                exported_fids.append(fid)
                if locked:
                    n_locked_adducts += 1

        # Explicitly append the 2 split slices of LCAT_MC_POS_0010 + LCAT_E_POS_0491 (clean core + off-RT slice)
        for special_fid, sids in [
            ("LCAT_MC_POS_0010_3p09m", ["LCAT_MC_SPEC_03365"]),
            ("LCAT_MC_POS_0010_3p59m", ["LCAT_MC_SPEC_03366"]),
            ("LCAT_E_POS_0491_6p72m", ["LCAT_MC_SPEC_00618", "LCAT_MC_SPEC_00620"]),
            ("LCAT_E_POS_0491_7p17m", ["LCAT_MC_SPEC_00619"]),
        ]:
            wrote_any = False
            for sid in sids:
                s = all_specs_by_id.get(sid)
                if s and write_mgf_block(fh, special_fid, s, s["polarity"], ""):
                    wrote_any = True
            if wrote_any:
                n_features_exported += 1
                exported_fids.append(special_fid)

    print(f"  Wrote {mgf_path}: {n_features_exported} features ({n_blocks_exported} MGF MS2 blocks, {n_locked_adducts} with locked ADDUCT)")

    # 8B. Export RDKit-validated plastchem_mpleach_fccdb_sirius.tsv
    if norman_list is None:
        norman_list, _, _ = load_suspect_databases()
    tsv_path = SIRIUS_DIR / "plastchem_mpleach_fccdb_sirius.tsv"
    n_tsv_valid = 0
    n_tsv_dropped = 0
    PLASTIC_CORE_SRCS = {"MPLEACH", "PLASTCHEM", "ECHAPLASTICS", "CPPDB_A", "CPPDB_B", "FCCDB"}
    if norman_list is not None:
        seen_can_ik = set()
        with open(tsv_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("smiles\tname\tid\tsource\n")
            for rec in norman_list:
                if not (rec["sources"] & PLASTIC_CORE_SRCS):
                    continue
                raw_smi = (rec["smiles"] or "").strip()
                if not raw_smi:
                    n_tsv_dropped += 1
                    continue
                # Take largest organic fragment if salt-separated '.'
                frag_smi = max(raw_smi.split("."), key=len) if "." in raw_smi else raw_smi
                mol = Chem.MolFromSmiles(frag_smi)
                if mol is None:
                    n_tsv_dropped += 1
                    continue
                # SIRIUS custom-db requires neutral single-component valid SMILES (skip disconnected/radicals/too large)
                if mol.GetNumAtoms() < 2 or Descriptors.ExactMolWt(mol) > 1500.0:
                    n_tsv_dropped += 1
                    continue
                can_smi = Chem.MolToSmiles(mol, canonical=True)
                try:
                    ik = Chem.MolToInchiKey(mol)
                except Exception:
                    ik = rec["inchikey"] or can_smi
                if ik in seen_can_ik:
                    continue
                seen_can_ik.add(ik)
                clean_name = re.sub(r"[\t\r\n]+", " ", (rec["name"] or ik)).strip()[:180]
                clean_id = re.sub(r"[\t\r\n]+", "_", (rec["ext_id"] or ik)).strip()[:80]
                clean_src = ";".join(sorted(rec["sources"] & PLASTIC_CORE_SRCS))
                fh.write(f"{can_smi}\t{clean_name}\t{clean_id}\t{clean_src}\n")
                n_tsv_valid += 1
        print(f"  Wrote {tsv_path}: {n_tsv_valid} RDKit-validated plastic compounds ({n_tsv_dropped} skipped/no-SMILES)")
    else:
        print("  [SKIP] plastchem_mpleach_fccdb_sirius.tsv waiting on NORMAN SLE CSVs")

    # 8C. Probe SIRIUS 6.6.4 CLI & write verified run_sirius6_v030.ps1
    sirius_exe = find_sirius_exe()
    cli_info = None
    ps1_path = SIRIUS_DIR / "run_sirius6_v030.ps1"
    if sirius_exe is not None:
        cli_info = probe_sirius_cli(sirius_exe)
        with open(SIRIUS_DIR / "sirius6_cli_probe.json", "w", encoding="utf-8") as fh:
            json.dump(cli_info, fh, indent=2)
        print(f"  Verified SIRIUS 6 executable: {sirius_exe} | version: {cli_info['version'][:120]}")
    else:
        print("  [INFO] sirius.exe not yet unpacked under", SIRIUS_TOOLS_DIR)

    exe_str = str(sirius_exe) if sirius_exe else str(_REPO_ROOT / "processed_data/tools/sirius6/sirius/sirius.exe")
    ps1_content = f'''<#
.SYNOPSIS
  Lipid CAT v0.3.0 — SIRIUS 6.6.4 Interactive Login & One-Click Batch Runner
  All CLI flags verified directly against SIRIUS 6.6.4 (`sirius.exe --help` / subcommand `--help`).

.USAGE
  Step 1 (Interactive login, run once):
      .\\run_sirius6_v030.ps1 -Step login -Email "your_academic_email@university.edu"

  Step 2 (Check login & license limits):
      .\\run_sirius6_v030.ps1 -Step status

  Step 3 (Build custom PlastChem/MPLEACH/FCCDB DB + run full SIRIUS/ZODIAC/CSI:FingerID/CANOPUS batch):
      .\\run_sirius6_v030.ps1 -Step run
#>

param(
    [ValidateSet("login", "status", "customdb", "run")]
    [string]$Step = "status",
    [string]$Email = "",
    [int]$Cores = 12
)

$ErrorActionPreference = "Stop"

$SiriusExe    = "{exe_str}"
$SiriusDir    = "{SIRIUS_DIR}"
$MgfInput     = Join-Path $SiriusDir "v030_priority_for_sirius.mgf"
$PlasticTsv   = Join-Path $SiriusDir "plastchem_mpleach_fccdb_sirius.tsv"
$CustomDbName = "PlastChemV030"
$CustomDbPath = Join-Path $SiriusDir "PlastChemV030.siriusdb"
$OutDir       = Join-Path $SiriusDir "sirius_out"
$ProjectFile  = Join-Path $OutDir "v030_priority.sirius"
$SummaryDir   = Join-Path $OutDir "summaries"

if (-not (Test-Path $SiriusExe)) {{
    throw "SIRIUS executable not found at: $SiriusExe"
}}

if ($Step -eq "login") {{
    if ([string]::IsNullOrWhiteSpace($Email)) {{
        $Email = Read-Host "Enter your SIRIUS / Bright Giant account email"
    }}
    Write-Host "Logging into SIRIUS 6.6.4 Web Services as $Email ..."
    & $SiriusExe login -u $Email -p
    if ($LASTEXITCODE -ne 0) {{ throw "SIRIUS login failed (exit $LASTEXITCODE)" }}
    & $SiriusExe login --show --limits
    exit 0
}}

if ($Step -eq "status") {{
    & $SiriusExe --version
    & $SiriusExe login --show --limits
    & $SiriusExe custom-db show
    exit 0
}}

if ($Step -eq "customdb" -or $Step -eq "run") {{
    if (-not (Test-Path $PlasticTsv)) {{
        throw "Plastic suspect TSV not found: $PlasticTsv"
    }}
    if (-not (Test-Path $CustomDbPath)) {{
        Write-Host "[1/2] Creating custom SIRIUS 6 database '$CustomDbName' at $CustomDbPath ..."
        & $SiriusExe custom-db create --location $CustomDbPath --name $CustomDbName --displayName $CustomDbName
        if ($LASTEXITCODE -ne 0) {{ throw "custom-db create failed (exit $LASTEXITCODE)" }}
        Write-Host "[2/2] Importing $PlasticTsv into '$CustomDbName' ..."
        & $SiriusExe custom-db import --db $CustomDbName $PlasticTsv
        if ($LASTEXITCODE -ne 0) {{ throw "custom-db import failed (exit $LASTEXITCODE)" }}
    }} else {{
        Write-Host "Custom SIRIUS 6 database already exists at $CustomDbPath (skipping create/import)."
    }}
    if ($Step -eq "customdb") {{
        & $SiriusExe custom-db show
        exit 0
    }}
}}

if ($Step -eq "run") {{
    if (-not (Test-Path $MgfInput)) {{
        throw "Input MGF not found: $MgfInput"
    }}
    New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
    New-Item -ItemType Directory -Force -Path $SummaryDir | Out-Null

    Write-Host "Running SIRIUS 6.6.4 full batch (formulas -> zodiac -> fingerprints -> canopus -> structures[PUBCHEM,NORMAN,$CustomDbName] -> write-summaries)..."
    & $SiriusExe `
        --cores $Cores `
        -i $MgfInput `
        -o $ProjectFile `
        formulas `
            -p orbitrap `
            --ppm-max 5.0 `
            --ppm-max-ms2 10.0 `
            -c 10 `
            -E "CHNOP[4]S[3]" `
            -i "[M+H]+,[M+NH3+H]+,[M+Na]+,[M+K]+,[M-H]-,[M+Cl]-,[M+CH2O2-H]-" `
            --no-isotope-filter `
            --compound-timeout 60 `
            --tree-timeout 20 `
        zodiac `
        fingerprints `
        canopus `
        structures `
            -d "PUBCHEM,NORMAN,$CustomDbName" `
        write-summaries `
            --format tsv `
            --top-hit-summary `
            --top-k-summary 5 `
            -o $SummaryDir

    if ($LASTEXITCODE -ne 0) {{ throw "SIRIUS batch run failed (exit $LASTEXITCODE)" }}
    Write-Host "SIRIUS 6.6.4 batch complete! Summaries written to: $SummaryDir"
}}
'''
    with open(ps1_path, "w", encoding="utf-8", newline="\r\n") as fh:
        fh.write(ps1_content)
    print(f"  Wrote verified PowerShell runner: {ps1_path}")

    # Save SIRIUS prep summary
    prep_summary = {
        "mgf_path": str(mgf_path),
        "mgf_sha256": sha256_file(mgf_path),
        "mgf_n_features": n_features_exported,
        "mgf_n_blocks": n_blocks_exported,
        "mgf_n_locked_adducts": n_locked_adducts,
        "tsv_path": str(tsv_path) if tsv_path.exists() else "",
        "tsv_sha256": sha256_file(tsv_path) if tsv_path.exists() else "",
        "tsv_n_valid_compounds": n_tsv_valid,
        "tsv_n_skipped": n_tsv_dropped,
        "ps1_path": str(ps1_path),
        "ps1_sha256": sha256_file(ps1_path),
        "sirius_exe_found": str(sirius_exe) if sirius_exe else "",
        "sirius_version": cli_info["version"] if cli_info else "",
    }
    with open(SIRIUS_DIR / "sirius_prep_summary.json", "w", encoding="utf-8") as fh:
        json.dump(prep_summary, fh, indent=2)
    return prep_summary, cli_info


def main():
    parser = argparse.ArgumentParser(description="Lipid CAT v0.3.0 Step 3B-1 Tier 3 & SIRIUS Prep")
    parser.add_argument(
        "--phases",
        nargs="+",
        default=["all"],
        choices=["all", "prestage", "adducts", "bleed", "kmd_si", "msbuddy", "suspects", "hubs", "sirius_prep"],
    )
    args = parser.parse_args()
    phases = set(args.phases)
    run_all = "all" in phases

    TIER3_DIR.mkdir(parents=True, exist_ok=True)
    SIRIUS_DIR.mkdir(parents=True, exist_ok=True)

    t_start = time.time()
    print(f"Loading v0.2.0 SQLite (read-only): {DB_PATH}")
    data = load_v020_data()
    print(f"Loaded {len(data['all_feats'])} features, {len(data['pms2'])} primary MS2 ({len(data['pms2_unann'])} unann), {len(data['prio_unann'])} priority unann, {len(data['all_specs'])} spectra.")

    df_adg = None
    df_kmd_si = None
    df_msb = None
    norman_list = None

    if run_all or "prestage" in phases:
        run_prestage_phase(data)
    if run_all or "adducts" in phases:
        df_adg = run_adduct_grouping_phase(data)
    if run_all or "bleed" in phases:
        run_continuous_eluter_phase(data)
    if run_all or "kmd_si" in phases:
        df_kmd_si = run_kmd_si_motif_phase(data)
    if run_all or "msbuddy" in phases:
        df_msb = run_msbuddy_phase(data, df_adg=df_adg)
    if run_all or "suspects" in phases:
        _, norman_list, _ = run_suspect_screening_phase(data, df_adg=df_adg, df_msb=df_msb, df_kmd_si=df_kmd_si)
    if run_all or "hubs" in phases:
        run_hubs_phase(data)
    if run_all or "sirius_prep" in phases:
        run_sirius_prep_phase(data, norman_list=norman_list)

    print(f"\nDone in {time.time() - t_start:.1f}s.")


if __name__ == "__main__":
    main()
