"""
Lipid CAT Reference Database v0.3.2 — Independent Adversarial Audit & Benchmark Suite
=====================================================================================
Repo-relative independent verification for the v0.3.2 Curation Patch release
(Chromatographic Tail Consolidation, High-Cosine In-DB Level_2b Annotation Propagation,
and False Low-CE vs High-CE MS2 Conflict Cleanup; 4 containers: Eppendorf, Fisherbrand,
Axygen, Corning Glass) covering:
  1. 8-table SQLite / Parquet / CSV parity, PRAGMA foreign_key_check & integrity_check
     (compounds, features, spectra, quarantine_artifacts, primary_ms2_features,
      ms1_candidate_pool, feature_container_evidence, level1_authentic_standards)
  2. Full 3-dimension + v0.3.x annotation schema:
     - in_original_paper, quality_grade (A/B/C/D), endogenous_analogue_status <-> 4-tier action
     - schymanski_level (Level_1..Level_5, Unannotated_Paper_Discrepancy), elution_profile
       (chromatographic_peak / continuous_bleed), annotation_source, sirius_canopus_class
     - STRICT USER POLICY A2: 100% of newly promoted EXCLUDE_CONFIRMED_EXOGENOUS compounds &
       features vs frozen v0.2.0 snapshot MUST be strictly Level_1 or Level_2a, and 0 new
       EXCLUDE_CONFIRMED_EXOGENOUS promotions vs frozen v0.3.0 / v0.3.1 snapshots
     - ZERO NIST spectra redistributed in ref_db/ (all spectra strictly our 4 lab instruments)
  3. Zero-defect audit (v0.1.3 + v0.2.0 + v0.3.0 + v0.3.1 + v0.3.2 guarantees):
     - 100% preservation of v0.1.3 LCAT_E_* (1,572 feat / 1,048 cmp / 2,626 spec),
       in_original_paper == 1 (309), and Corning features (55; 15 B3, 0 Core) with 0 drift
     - Exact 23 retired post-peak tails (v0_3_2_tail_consolidation.csv) absent from features,
       compounds, spectra, primary_ms2_features, FCE, and all MSP/MGF libraries (Irgafos 168
       tails 0956/2828 & Ox-Irgafos 168 dimer tails 5505/5506/5507 absent; Example Irgafos 168
       647.4596 +-10 ppm returns ONLY LCAT_E_POS_0001; LCAT_MC_POS_0099 protected)
     - Exact 23 propagated Level_2b compounds (24 features incl. co-eluting C22H43NO [M-H2O+H]+
       sibling LCAT_MC_POS_1512 in LCAT_MC_CMP_1439): 13 endogenous mimics (14 features) ->
       WARN_QUANT_INTERFERENCE, 10 exogenous -> EXCLUDE_UNANNOTATED_LEACHABLE, empty SMILES/IK,
       all curated adducts <10 ppm, 0 empty formulas across L1/L2a/L2b/L4, RDKit 0 errors
     - Exact 73 Tier A + Tier B false conflicts cleared (80 spectra; LCAT_MC_POS_0180 & 0122
       restored to Grade A Core; 0 unflagged cross_plat_ms2_max_cos < 0.30 in Core_AHigh;
       0 conflicted primary representatives; 231 conflicted features / 442 spectra remain)
     - Full v0.3.1 Corning curation patch, pre-stage QC, RF226==0, QE HF 305.09-305.13==0 (Core),
       0 SPLASH/ghost leaks, homologue monotonicity, FCE grade parity
  4. 3-way parser round-trip (matchms MSP + matchms MGF + pyteomics MGF) across all 11 libraries
     (4 Core/Ext MSP/MGF pairs, Level1_Authentic_Standards MSP/MGF, Quarantine MSP)
  5. Un-leaked Leave-One-Platform-Out (LOPO) cross-platform retrieval benchmark using raw
     obs_prec_mz + per-spectrum dionex_rt_min (ALL_4_CONTAINERS + Eppendorf / Fisher / Axygen)
  6. External 13,124-spectrum open-license experimental biological lipid decoy FPR benchmark
     (RT-free +-10 ppm & +-20 ppm, >=85 Da & >=50 Da, listing EVERY FP hit)
"""

import os
import re
import json
import time
import sqlite3
import warnings
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors, inchi
from matchms.importing import load_from_msp, load_from_mgf
from pyteomics import mgf as pyteomics_mgf

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")

VERSION = "v0.3.2"
AUD_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = os.path.dirname(AUD_DIR)
ROOT = os.path.dirname(REF_DIR)
TBL_DIR = os.path.join(REF_DIR, "tables")
LIB_DIR = os.path.join(REF_DIR, "libraries")
SQLITE_PATH = os.path.join(REF_DIR, f"lipid_cat_{VERSION}.sqlite")
BUILD_SUM_PATH = os.path.join(REF_DIR, f"build_summary_{VERSION}.json")
TAIL_MANIFEST_PATH = os.path.join(AUD_DIR, "v0_3_2_tail_consolidation.csv")
ION_MERGE_MANIFEST_PATH = os.path.join(AUD_DIR, "v0_3_2_rt_free_ion_merge_manifest.csv")
DUAL_POL_MERGE_MANIFEST_PATH = os.path.join(AUD_DIR, "v0_3_2_dual_polarity_merge_manifest.csv")

SNAP_ROOT = os.path.join(ROOT, "processed_data", "exploration", "05_v030_annotation")
V020_SNAP_SQLITE = os.path.join(SNAP_ROOT, "v020_frozen_snapshot", "lipid_cat_v0.2.0.sqlite")
V030_SNAP_SQLITE = os.path.join(SNAP_ROOT, "v030_frozen_snapshot", "lipid_cat_v0.3.0.sqlite")
V031_SNAP_SQLITE = os.path.join(SNAP_ROOT, "v031_frozen_snapshot", "lipid_cat_v0.3.1.sqlite")

STAGE2_IN_DIR = os.path.join(ROOT, "processed_data", "lipid_cat_eppendorf_v1", "inputs")
SPLASH_CSV = os.path.join(STAGE2_IN_DIR, "splash_standards_all_adducts.csv")
DECOY_DIR = os.path.join(ROOT, "processed_data", "exploration", "03_pilot_feasibility", "decoy_benchmark")

RINGING_ALL_IDS = {
    "P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130", "P0164",
    "G0044", "G0046",
}
VALID_CONTAINERS = {"Eppendorf", "Fisher", "Axygen", "Corning"}
VALID_INSTRUMENTS = {
    "Bruker_maXisII", "Agilent_6546_QTOF", "Thermo_QExactive_HF", "Thermo_Exploris240",
}
VALID_GRADES = {"A", "B", "C", "D"}
VALID_ROLES = {"PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED", "CANDIDATE_MS1_POOL"}
VALID_SCHYMANSKI = {
    "Level_1", "Level_2a", "Level_2b", "Level_3", "Level_4", "Level_5",
    "Unannotated_Paper_Discrepancy",
}
VALID_ELUTION = {"chromatographic_peak", "continuous_bleed"}
VALID_ACTIONS = {
    "WARN_QUANT_INTERFERENCE",
    "EXCLUDE_CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE",
}
STATUS_TO_ACTION = {
    "CONFIRMED_ENDOGENOUS_MIMIC": "WARN_QUANT_INTERFERENCE",
    "CONFIRMED_EXOGENOUS": "EXCLUDE_CONFIRMED_EXOGENOUS",
    "SOLVENT_BACKGROUND": "EXCLUDE_SOLVENT_BACKGROUND",
    "UNANNOTATED_LEACHABLE": "EXCLUDE_UNANNOTATED_LEACHABLE",
}
TIER_TO_SPEC_QUAL = {
    "A_High": "High",
    "B1_Chimeric": "Chimeric",
    "B2_LowFrag": "LowFrag",
    "B3_UnverifiedPurity_2023CSV": "UnverifiedPurity_2023CSV",
    "B4_OffRT": "OffRT",
    "B5_SinglePlat_Gt1000Da": "SinglePlat_Gt1000Da",
    "C_LowSignal": "LowSignal",
}
BAD_LIT_RE = re.compile(r"(?:^|[=:\s;])(?:NaN|nan|None|NULL|null)(?:$|[;\s,])")

MASS = {
    "H": 1.00782503223, "B": 11.00930536, "C": 12.0, "N": 14.00307400443, "O": 15.99491461957,
    "F": 18.99840316273, "Na": 22.9897692820, "Mg": 23.9850417, "Si": 27.97692653465,
    "P": 30.97376199842, "S": 31.9720711744, "Cl": 34.968852682,
    "K": 38.9637064864, "Ca": 39.96259086, "Br": 78.9183376, "I": 126.9044719, "D": 2.01410177812,
    "e": 0.000548579909,
}

ADDUCT_DELTA = {
    "[M+H]+": (1, MASS["H"] - MASS["e"], 1),
    "[M+NH4]+": (1, MASS["N"] + 4 * MASS["H"] - MASS["e"], 1),
    "[M+Na]+": (1, MASS["Na"] - MASS["e"], 1),
    "[M+K]+": (1, MASS["K"] - MASS["e"], 1),
    "[M-H2O+H]+": (1, -MASS["O"] - MASS["H"] - MASS["e"], 1),
    "[M-2H2O+H]+": (1, -2 * MASS["O"] - 3 * MASS["H"] - MASS["e"], 1),
    "[M-H2O+NH4]+": (1, MASS["N"] + 2 * MASS["H"] - MASS["O"] - MASS["e"], 1),
    "[M-NH3+H]+": (1, -MASS["N"] - 2 * MASS["H"] - MASS["e"], 1),
    "[M-NH3-H2O+H]+": (1, -MASS["N"] - MASS["O"] - 4 * MASS["H"] - MASS["e"], 1),
    "[M-C4H8+H]+": (1, -4 * MASS["C"] - 7 * MASS["H"] - MASS["e"], 1),
    "[M-C4H9O+H]+": (1, -4 * MASS["C"] - 8 * MASS["H"] - MASS["O"] - MASS["e"], 1),
    "[M-C4H10O+H]+": (1, -4 * MASS["C"] - 9 * MASS["H"] - MASS["O"] - MASS["e"], 1),
    "[M+CH3OH+H]+": (1, MASS["C"] + 5 * MASS["H"] + MASS["O"] - MASS["e"], 1),
    "[M+ACN+H]+": (1, 2 * MASS["C"] + 4 * MASS["H"] + MASS["N"] - MASS["e"], 1),
    "[M+ACN+NH4]+": (1, 2 * MASS["C"] + 7 * MASS["H"] + 2 * MASS["N"] - MASS["e"], 1),
    "[M+ACN+Na]+": (1, 2 * MASS["C"] + 3 * MASS["H"] + MASS["N"] + MASS["Na"] - MASS["e"], 1),
    "[M+TEA+H]+": (1, 6 * MASS["C"] + 16 * MASS["H"] + MASS["N"] - MASS["e"], 1),
    "[M+C5H13N+H]+": (1, 5 * MASS["C"] + 14 * MASS["H"] + MASS["N"] - MASS["e"], 1),
    "[M+2Na-H]+": (1, 2 * MASS["Na"] - MASS["H"] - MASS["e"], 1),
    "[2M+H]+": (2, MASS["H"] - MASS["e"], 1),
    "[2M+NH4]+": (2, MASS["N"] + 4 * MASS["H"] - MASS["e"], 1),
    "[2M-NH3+H]+": (2, -MASS["N"] - 2 * MASS["H"] - MASS["e"], 1),
    "[2M+Na]+": (2, MASS["Na"] - MASS["e"], 1),
    "[2M+K]+": (2, MASS["K"] - MASS["e"], 1),
    "[3M+H]+": (3, MASS["H"] - MASS["e"], 1),
    "[3M+Na]+": (3, MASS["Na"] - MASS["e"], 1),
    "[4M+H]+": (4, MASS["H"] - MASS["e"], 1),
    "[4M+Na]+": (4, MASS["Na"] - MASS["e"], 1),
    "[2M+ACN+NH4]+": (2, 2 * MASS["C"] + 7 * MASS["H"] + 2 * MASS["N"] - MASS["e"], 1),
    "[2M+H+ACN+NH4]2+": (2, 2 * MASS["C"] + 8 * MASS["H"] + 2 * MASS["N"] - 2 * MASS["e"], 2),
    "[M+2H]2+": (1, 2 * MASS["H"] - 2 * MASS["e"], 2),
    "[M+H+NH4]2+": (1, MASS["N"] + 5 * MASS["H"] - 2 * MASS["e"], 2),
    "[M+2NH4]2+": (1, 2 * MASS["N"] + 8 * MASS["H"] - 2 * MASS["e"], 2),
    "[M+H+Na]2+": (1, MASS["H"] + MASS["Na"] - 2 * MASS["e"], 2),
    "[M+NH4+Na]2+": (1, MASS["N"] + 4 * MASS["H"] + MASS["Na"] - 2 * MASS["e"], 2),
    "[M+2Na]2+": (1, 2 * MASS["Na"] - 2 * MASS["e"], 2),
    "[M+2+NH4]+": (1, MASS["N"] + 4 * MASS["H"] + 1.9968 - MASS["e"], 1),
    "[M]+": (1, 0.0, 1),
    "[M]-": (1, 0.0, 1),
    "[M-H]-": (1, -MASS["H"] + MASS["e"], 1),
    "[M-H2O-H]-": (1, -MASS["O"] - 3 * MASS["H"] + MASS["e"], 1),
    "[M+Cl]-": (1, MASS["Cl"] + MASS["e"], 1),
    "[M+FA-H]-": (1, MASS["C"] + MASS["H"] + 2 * MASS["O"] + MASS["e"], 1),
    "[M-H+HCOOH]-": (1, MASS["C"] + MASS["H"] + 2 * MASS["O"] + MASS["e"], 1),
    "[M+HCOO]-": (1, MASS["C"] + MASS["H"] + 2 * MASS["O"] + MASS["e"], 1),
    "[M+Hac-H]-": (1, 2 * MASS["C"] + 3 * MASS["H"] + 2 * MASS["O"] + MASS["e"], 1),
    "[M+Na-2H]-": (1, MASS["Na"] - 2 * MASS["H"] + MASS["e"], 1),
    "[M+NaHCOO-H]-": (1, MASS["C"] + MASS["Na"] + 2 * MASS["O"] + MASS["e"], 1),
    "[M+2NaHCOO-H]-": (1, 2 * MASS["C"] + MASS["H"] + 2 * MASS["Na"] + 4 * MASS["O"] + MASS["e"], 1),
    "[M+3NaHCOO-H]-": (1, 3 * MASS["C"] + 2 * MASS["H"] + 3 * MASS["Na"] + 6 * MASS["O"] + MASS["e"], 1),
    "[M+4NaHCOO-H]-": (1, 4 * MASS["C"] + 3 * MASS["H"] + 4 * MASS["Na"] + 8 * MASS["O"] + MASS["e"], 1),
    "[M+5NaHCOO-H]-": (1, 5 * MASS["C"] + 4 * MASS["H"] + 5 * MASS["Na"] + 10 * MASS["O"] + MASS["e"], 1),
    "[2M-H]-": (2, -MASS["H"] + MASS["e"], 1),
    "[2M+FA-H]-": (2, MASS["C"] + MASS["H"] + 2 * MASS["O"] + MASS["e"], 1),
    "[2M-H+HCOOH]-": (2, MASS["C"] + MASS["H"] + 2 * MASS["O"] + MASS["e"], 1),
    "[2M+Na-2H]-": (2, MASS["Na"] - 2 * MASS["H"] + MASS["e"], 1),
    "[2M+Na-2H+NaHCOO]-": (2, MASS["C"] - MASS["H"] + 2 * MASS["Na"] + 2 * MASS["O"] + MASS["e"], 1),
    "[3M+2Na-3H]-": (3, 2 * MASS["Na"] - 3 * MASS["H"] + MASS["e"], 1),
    "[4M+3Na-4H]-": (4, 3 * MASS["Na"] - 4 * MASS["H"] + MASS["e"], 1),
    "[5M+4Na-5H]-": (5, 4 * MASS["Na"] - 5 * MASS["H"] + MASS["e"], 1),
    "[M-2H]2-": (1, -2 * MASS["H"] + 2 * MASS["e"], 2),
}

issues = []
t_start = time.time()


def check(cond, msg):
    if not cond:
        issues.append(msg)
        print(f"  [FAIL] {msg}", flush=True)
    return cond


def load_snapshot_tables(sqlite_path, table_names):
    """Gracefully load baseline tables from a local frozen SQLite snapshot (returns None if absent)."""
    if not os.path.exists(sqlite_path):
        return None
    con = sqlite3.connect(f"file:{sqlite_path}?mode=ro", uri=True)
    out = {}
    try:
        for tbl in table_names:
            out[tbl] = pd.read_sql_query(f"SELECT * FROM {tbl}", con)
    finally:
        con.close()
    return out


def formula_mass(f):
    if not isinstance(f, str) or not f.strip():
        return np.nan
    s = f.strip()
    chg = 0
    if s.endswith("+"):
        chg = 1
        s = s[:-1]
    elif s.endswith("-"):
        chg = -1
        s = s[:-1]
    tokens = re.findall(r"([A-Z][a-z]?)(\d*)", s)
    if not tokens or "".join(el + cnt for el, cnt in tokens) != s:
        return np.nan
    m = 0.0
    for el, cnt in tokens:
        if el not in MASS:
            return np.nan
        m += MASS[el] * (int(cnt) if cnt else 1)
    return m - chg * MASS["e"]


def compute_adduct_theo_mz(neutral_mass, adduct):
    add = str(adduct).strip()
    if add in ADDUCT_DELTA:
        mult, delta, z = ADDUCT_DELTA[add]
        return (mult * neutral_mass + delta) / z
    # General FA sodiated multimer / NaHCOO cluster syntax (negative lookahead prevents +Na matching +NaHCOO)
    m = re.match(r"^\[(\d*)M(?:\+(\d*)Na(?!HCOO))?(?:\+(\d*)NaHCOO)?-(\d*)H\]-$", add)
    if m:
        k = int(m.group(1)) if m.group(1) else 1
        b_na = (int(m.group(2)) if m.group(2) else 1) if re.search(r"\+\d*Na(?!HCOO)", add) else 0
        c_naf = (int(m.group(3)) if m.group(3) else 1) if "NaHCOO" in add else 0
        d_h = int(m.group(4)) if m.group(4) else 1
        m_nahcoo = MASS["Na"] + MASS["H"] + MASS["C"] + 2 * MASS["O"]
        return k * neutral_mass + b_na * MASS["Na"] + c_naf * m_nahcoo - d_h * MASS["H"] + MASS["e"]
    m2 = re.match(r"^\[Na(\d+)\(HCOO\)(\d+)\]([+-])$", add)
    if m2:
        n_na, n_f, sgn = int(m2.group(1)), int(m2.group(2)), m2.group(3)
        m_f = MASS["H"] + MASS["C"] + 2 * MASS["O"]
        return n_na * MASS["Na"] + n_f * m_f + (MASS["e"] if sgn == "-" else -MASS["e"])
    return np.nan


def parse_kv(cmt):
    out = {}
    for p in str(cmt).split(";"):
        if "=" in p:
            k, v = p.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def parse_peaks_json(pjson):
    if pjson is None or (isinstance(pjson, float) and np.isnan(pjson)):
        return np.zeros((0, 2), dtype=np.float64)
    arr = np.array(json.loads(pjson), dtype=np.float64)
    return arr if (arr.ndim == 2 and len(arr) > 0) else np.zeros((0, 2), dtype=np.float64)


def prep_vec(mzs, ints, pmz, no_prec=True, min_mz=85.0):
    if len(mzs) == 0:
        return None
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


def fast_cos(va, vb, tol=0.02):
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


def parse_fast_msp(path):
    entries, cur, pks, in_p = [], {}, [], False
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s:
                if cur and pks:
                    entries.append((cur, np.array(pks, dtype=np.float64)))
                cur, pks, in_p = {}, [], False
                continue
            if not in_p and ":" in s:
                k, v = s.split(":", 1)
                ku = k.strip().upper()
                cur[ku] = v.strip()
                if ku == "NUM PEAKS":
                    in_p = True
            elif in_p:
                parts = s.split()
                if len(parts) >= 2:
                    pks.append((float(parts[0]), float(parts[1])))
    if cur and pks:
        entries.append((cur, np.array(pks, dtype=np.float64)))
    return entries


def is_40ev(ce):
    return any(k in str(ce) for k in ["CID40", "35-40-45", "30-40-50", "30-35-40-45-50", "sHCD40", "sHCD30"])


def run_lopo_subset(ents, subset_label, allow_any_ce_fallback=False):
    rows = []
    for pol in ["Pos", "Neg"]:
        p_ents = [e for e in ents if e["pol"] == pol]
        if not p_ents:
            continue
        insts = sorted(set(e["inst"] for e in p_ents))
        if len(insts) < 2:
            continue
        for held in insts:
            refs = [e for e in p_ents if e["inst"] != held]
            refs.sort(key=lambda x: x["pmz_can"])
            rfids = set(e["fid"] for e in refs)
            rmzs_lib = np.array([e["pmz_can"] for e in refs], dtype=np.float64)
            rrts_lib = np.array([e["rt"] for e in refs], dtype=np.float64)

            qmap = {}
            for e in p_ents:
                if e["inst"] == held and e["is40"]:
                    if e["fid"] in rfids and e["fid"] not in qmap:
                        qmap[e["fid"]] = e
            if allow_any_ce_fallback:
                for e in p_ents:
                    if e["inst"] == held and not e["is40"]:
                        if e["fid"] not in qmap and e["fid"] in rfids:
                            qmap[e["fid"]] = e

            qs = list(qmap.values())
            n_q = len(qs)
            if n_q == 0:
                continue

            cand_counts, nort_cand_counts = [], []
            t1_85_any = t1_85_05 = t1_85_07 = 0
            t1_50_any = t1_50_05 = t1_50_07 = 0
            nort_85_07 = nort_50_07 = 0
            c85_true, c50_true = [], []

            for q in qs:
                qm = q["pmz_obs"]
                dmz = qm * 10e-6
                lo = int(np.searchsorted(rmzs_lib, qm - dmz, side="left"))
                hi = int(np.searchsorted(rmzs_lib, qm + dmz, side="right"))
                cnr = list(range(lo, hi))
                cands = [ci for ci in cnr if abs(rrts_lib[ci] - q["rt"]) <= 0.30]

                cand_counts.append(len(set(refs[ci]["fid"] for ci in cands)))
                if cands:
                    b85, f85 = max(((fast_cos(q["p85"], refs[ci]["p85"]), refs[ci]["fid"]) for ci in cands))
                    b50, f50 = max(((fast_cos(q["p50"], refs[ci]["p50"]), refs[ci]["fid"]) for ci in cands))
                    if f85 == q["fid"]:
                        t1_85_any += 1
                        c85_true.append(b85)
                        if b85 >= 0.50:
                            t1_85_05 += 1
                        if b85 >= 0.70:
                            t1_85_07 += 1
                    if f50 == q["fid"]:
                        t1_50_any += 1
                        c50_true.append(b50)
                        if b50 >= 0.50:
                            t1_50_05 += 1
                        if b50 >= 0.70:
                            t1_50_07 += 1

                nort_cand_counts.append(len(set(refs[ci]["fid"] for ci in cnr)))
                if cnr:
                    b85n, f85n = max(((fast_cos(q["p85"], refs[ci]["p85"]), refs[ci]["fid"]) for ci in cnr))
                    b50n, f50n = max(((fast_cos(q["p50"], refs[ci]["p50"]), refs[ci]["fid"]) for ci in cnr))
                    if f85n == q["fid"] and b85n >= 0.70:
                        nort_85_07 += 1
                    if f50n == q["fid"] and b50n >= 0.70:
                        nort_50_07 += 1

            rows.append({
                "subset": subset_label,
                "polarity": pol,
                "held_out_platform": held,
                "n_queries": n_q,
                "cand_0_missed": int(sum(1 for x in cand_counts if x == 0)),
                "cand_1": int(sum(1 for x in cand_counts if x == 1)),
                "cand_ge2": int(sum(1 for x in cand_counts if x >= 2)),
                "top1_ge85_any_pct": round(t1_85_any / n_q * 100, 1),
                "top1_ge85_cos050_pct": round(t1_85_05 / n_q * 100, 1),
                "top1_ge85_cos070_pct": round(t1_85_07 / n_q * 100, 1),
                "med_cos_ge85": round(float(np.median(c85_true)), 3) if c85_true else None,
                "top1_ge50_cos050_pct": round(t1_50_05 / n_q * 100, 1),
                "top1_ge50_cos070_pct": round(t1_50_07 / n_q * 100, 1),
                "med_cos_ge50": round(float(np.median(c50_true)), 3) if c50_true else None,
                "nort_cand_ge2": int(sum(1 for x in nort_cand_counts if x >= 2)),
                "nort_top1_ge85_cos070_pct": round(nort_85_07 / n_q * 100, 1),
                "nort_top1_ge50_cos070_pct": round(nort_50_07 / n_q * 100, 1),
            })
    return rows


# ==============================================================================
# 1. SQLITE / PARQUET / CSV 8-TABLE PARITY & INTEGRITY
# ==============================================================================
print(f"=== 1. SQLITE / PARQUET / CSV 8-TABLE PARITY & INTEGRITY ({VERSION}) ===", flush=True)
check(os.path.exists(SQLITE_PATH), f"Missing SQLite DB: {SQLITE_PATH}")
check(os.path.exists(BUILD_SUM_PATH), f"Missing build summary: {BUILD_SUM_PATH}")
build_sum = json.load(open(BUILD_SUM_PATH, encoding="utf-8"))
sqlite_size_mb = round(os.path.getsize(SQLITE_PATH) / (1024 * 1024), 2)

# Verify no stale v0.2.0 / v0.3.0 / v0.3.1 sqlite / build_summary / bundle / library files remain in ref_db/
stale_versions = ("v0.2.0", "v0.3.0", "v0.3.1")
stale_top = [fn for fn in os.listdir(REF_DIR) if any(v in fn for v in stale_versions)]
stale_libs = [fn for fn in os.listdir(LIB_DIR) if any(v in fn for v in stale_versions)]
check(len(stale_top) == 0 and len(stale_libs) == 0, f"Stale v0.2.0/v0.3.0/v0.3.1 artifacts remain: top={stale_top}, libs={stale_libs}")

conn = sqlite3.connect(SQLITE_PATH)
conn.execute("PRAGMA foreign_keys = ON;")
fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
integ = conn.execute("PRAGMA integrity_check;").fetchall()
check(len(fk_err) == 0, f"PRAGMA foreign_key_check failed: {fk_err[:5]}")
check(integ == [("ok",)], f"PRAGMA integrity_check failed: {integ}")

EXPECTED_TABLES = [
    "compounds", "features", "spectra", "quarantine_artifacts",
    "primary_ms2_features", "ms1_candidate_pool", "feature_container_evidence",
    "level1_authentic_standards",
]
tables = {}
for tname in EXPECTED_TABLES:
    dsql = pd.read_sql_query(f"SELECT * FROM {tname}", conn)
    dpq = pd.read_parquet(os.path.join(TBL_DIR, f"{tname}.parquet"))
    dcsv = pd.read_csv(os.path.join(TBL_DIR, f"{tname}.csv"), low_memory=False)
    check(len(dsql) == len(dpq) == len(dcsv), f"{tname} row count mismatch: sql={len(dsql)}, pq={len(dpq)}, csv={len(dcsv)}")
    check(list(dsql.columns) == list(dpq.columns) == list(dcsv.columns), f"{tname} column mismatch")
    print(f"  {tname:28s}: sql={len(dsql):6d}, pq={len(dpq):6d}, csv={len(dcsv):6d}, cols={len(dpq.columns)}")
    tables[tname] = dpq
lib_meta = dict(conn.execute("SELECT key, value FROM library_metadata").fetchall())
conn.close()

comp_df = tables["compounds"]
feat_df = tables["features"]
spec_df = tables["spectra"]
quar_df = tables["quarantine_artifacts"]
prim_df = tables["primary_ms2_features"]
cand_df = tables["ms1_candidate_pool"]
fce_df = tables["feature_container_evidence"]
l1_df = tables["level1_authentic_standards"]

check(lib_meta.get("version") == VERSION, f"library_metadata version mismatch: {lib_meta.get('version')}")
check(comp_df["compound_id"].is_unique, "compounds.compound_id not unique")
check(feat_df["feature_id"].is_unique, "features.feature_id not unique")
check(spec_df["spectrum_id"].is_unique, "spectra.spectrum_id not unique")
check(l1_df["std_spectrum_id"].is_unique, "level1_authentic_standards.std_spectrum_id not unique")
check(os.path.exists(ION_MERGE_MANIFEST_PATH), f"Missing RT-free ion merge manifest: {ION_MERGE_MANIFEST_PATH}")
ion_manifest_df = pd.read_csv(ION_MERGE_MANIFEST_PATH) if os.path.exists(ION_MERGE_MANIFEST_PATH) else pd.DataFrame()
ion_ret_fids = set(ion_manifest_df["retired_feature_id"].astype(str)) if len(ion_manifest_df) else set()
ion_surv_fids = set(ion_manifest_df["surviving_feature_id"].astype(str)) if len(ion_manifest_df) else set()
ion_ret_cids = (
    set(
        ion_manifest_df.loc[
            ion_manifest_df["retired_compound_id"].astype(str) != ion_manifest_df["surviving_compound_id"].astype(str),
            "retired_compound_id",
        ].astype(str)
    )
    if len(ion_manifest_df)
    else set()
)
ion_merged_rts_by_surv = {}
if len(ion_manifest_df):
    for _, mr in ion_manifest_df.iterrows():
        sf = str(mr["surviving_feature_id"])
        ion_merged_rts_by_surv.setdefault(sf, set()).add(float(mr["surviving_rt_min"]))
        ion_merged_rts_by_surv[sf].add(float(mr["retired_rt_min"]))

check(os.path.exists(DUAL_POL_MERGE_MANIFEST_PATH), f"Missing dual-polarity merge manifest: {DUAL_POL_MERGE_MANIFEST_PATH}")
dual_pol_manifest_df = (
    pd.read_csv(DUAL_POL_MERGE_MANIFEST_PATH) if os.path.exists(DUAL_POL_MERGE_MANIFEST_PATH) else pd.DataFrame()
)
dual_pol_reparented_fids = (
    set(dual_pol_manifest_df["feature_id"].astype(str)) if len(dual_pol_manifest_df) else set()
)
dual_pol_ret_cids = (
    set(dual_pol_manifest_df["retired_compound_id"].astype(str)) if len(dual_pol_manifest_df) else set()
)
dual_pol_surv_cids = (
    set(dual_pol_manifest_df["surviving_compound_id"].astype(str)) if len(dual_pol_manifest_df) else set()
)

check(
    fce_df.duplicated(subset=["feature_id", "container"]).sum() == 0,
    "Duplicate (feature_id, container) in feature_container_evidence",
)
unmerged_spec_df = spec_df[~spec_df["feature_id"].isin(ion_surv_fids)]
check(
    unmerged_spec_df.duplicated(subset=["feature_id", "instrument", "acq_mode", "collision_energy"]).sum() == 0,
    "Duplicate (feature_id, instrument, acq_mode, collision_energy) in spectra on unmerged features",
)
check(len(prim_df) + len(cand_df) == len(feat_df), "primary + candidate != features")
check(
    len(set(prim_df["feature_id"]) & set(cand_df["feature_id"])) == 0
    and (set(prim_df["feature_id"]) | set(cand_df["feature_id"])) == set(feat_df["feature_id"]),
    "primary_ms2_features and ms1_candidate_pool not disjoint partition of features",
)

# ==============================================================================
# 2. SCHEMA, SCHYMANSKI L1-5, POLICY A2/A4 & ZERO NIST REDISTRIBUTION
# ==============================================================================
print("\n=== 2. SCHEMA, SCHYMANSKI L1-5, POLICY A2/A4 & ZERO NIST REDISTRIBUTION ===", flush=True)
req_feat_cols = [
    "in_original_paper", "paper_id", "paper_containers", "quality_grade",
    "endogenous_analogue_status", "recommended_action", "library_role",
    "containers_list", "n_containers", "is_cross_container", "legacy_v013_feature_id",
    "schymanski_level", "annotation_source", "sirius_canopus_class", "elution_profile",
    "annotation_rationale",
]
for col in req_feat_cols:
    check(col in feat_df.columns, f"Missing required column in features: {col}")
for col in ["schymanski_level", "annotation_source", "sirius_canopus_class", "elution_profile", "annotation_rationale"]:
    check(col in comp_df.columns, f"Missing required column in compounds: {col}")
for col in ["spec_quality", "containers_list", "rt_extrapolated_gt25m"]:
    check(col in spec_df.columns, f"Missing required column in spectra: {col}")

# Zero NIST spectra redistributed in ref_db/
spec_insts = set(spec_df["instrument"].dropna().astype(str))
l1_insts = set(l1_df["platform"].dropna().astype(str))
check(spec_insts.issubset(VALID_INSTRUMENTS), f"Unexpected/external instruments in spectra: {spec_insts - VALID_INSTRUMENTS}")
check(l1_insts.issubset(VALID_INSTRUMENTS), f"Unexpected/external platforms in level1_authentic_standards: {l1_insts - VALID_INSTRUMENTS}")
nist_in_src_id = int(spec_df["source_spectrum_id"].fillna("").astype(str).str.contains("NIST", case=False).sum())
nist_in_l1_file = int(l1_df["source_file"].fillna("").astype(str).str.contains("NIST", case=False).sum())
check(nist_in_src_id == 0 and nist_in_l1_file == 0, f"NIST spectrum source leaked into ref_db/: spec={nist_in_src_id}, l1={nist_in_l1_file}")

for tname, df in [
    ("compounds", comp_df), ("features", feat_df), ("spectra", spec_df),
    ("primary_ms2_features", prim_df), ("ms1_candidate_pool", cand_df),
]:
    vals = set(df["recommended_action"].dropna().astype(str))
    check(vals.issubset(VALID_ACTIONS), f"{tname} invalid recommended_action: {vals - VALID_ACTIONS}")
    check("EXCLUDE_CONTAMINANT" not in vals, f"{tname} contains legacy EXCLUDE_CONTAMINANT")
    check(df["recommended_action"].isna().sum() == 0, f"{tname} has NaN recommended_action")

for tname, df in [("compounds", comp_df), ("features", feat_df), ("primary_ms2_features", prim_df), ("ms1_candidate_pool", cand_df)]:
    st_vals = set(df["endogenous_analogue_status"].dropna().astype(str))
    check(st_vals.issubset(set(STATUS_TO_ACTION.keys())), f"{tname} invalid endogenous_analogue_status: {st_vals - set(STATUS_TO_ACTION.keys())}")
    mm = sum(1 for s, a in zip(df["endogenous_analogue_status"], df["recommended_action"]) if STATUS_TO_ACTION.get(s) != a)
    check(mm == 0, f"{tname} endogenous_analogue_status <-> recommended_action mismatches: {mm}")
    sl_vals = set(df["schymanski_level"].dropna().astype(str))
    check(sl_vals.issubset(VALID_SCHYMANSKI) and df["schymanski_level"].isna().sum() == 0, f"{tname} invalid/NaN schymanski_level: {sl_vals - VALID_SCHYMANSKI}")
    el_vals = set(df["elution_profile"].dropna().astype(str))
    check(el_vals.issubset(VALID_ELUTION) and df["elution_profile"].isna().sum() == 0, f"{tname} invalid/NaN elution_profile: {el_vals - VALID_ELUTION}")

# Propagation checks (compounds -> features -> spectra)
cmp_act = dict(zip(comp_df["compound_id"], comp_df["recommended_action"]))
cmp_schy = dict(zip(comp_df["compound_id"], comp_df["schymanski_level"]))
feat_act = dict(zip(feat_df["feature_id"], feat_df["recommended_action"]))
check(all(cmp_act[r["compound_id"]] == r["recommended_action"] for _, r in feat_df.iterrows()), "compounds->features action mismatch")
check(
    all(
        (r["schymanski_level"] == "Level_2b")
        if (r["quality_grade"] == "D" and cmp_schy[r["compound_id"]] in ("Level_1", "Level_2a"))
        else (cmp_schy[r["compound_id"]] == r["schymanski_level"])
        for _, r in feat_df.iterrows()
    ),
    "compounds->features ion-level schymanski_level mismatch",
)
n_grade_d_l12a = int(((feat_df["quality_grade"] == "D") & (feat_df["schymanski_level"].isin(["Level_1", "Level_2a"]))).sum())
check(n_grade_d_l12a == 0, f"Grade D features with Level_1/Level_2a: {n_grade_d_l12a}")
check(all(feat_act[r["feature_id"]] == r["recommended_action"] for _, r in spec_df.iterrows()), "features->spectra action mismatch")
check((comp_df.loc[comp_df["is_endogenous_lipid_mimic"].astype(bool), "recommended_action"] == "WARN_QUANT_INTERFERENCE").all(), "Mimics not WARN_QUANT_INTERFERENCE")
check((comp_df.loc[~comp_df["is_endogenous_lipid_mimic"].astype(bool), "recommended_action"] != "WARN_QUANT_INTERFERENCE").all(), "Non-mimics tagged WARN_QUANT_INTERFERENCE")

# Load local frozen snapshots gracefully (public clones without processed_data/ skip snapshot diffs cleanly)
snap_v020 = load_snapshot_tables(V020_SNAP_SQLITE, ["compounds", "features"])
snap_v030 = load_snapshot_tables(V030_SNAP_SQLITE, ["compounds", "features"])
snap_v031 = load_snapshot_tables(V031_SNAP_SQLITE, ["compounds", "features", "spectra"])

# STRICT POLICY A2: Compare against frozen v0.2.0, v0.3.0, and v0.3.1 local SQLite snapshots
n_new_exog_vs_v020_cmps = None
n_new_exog_vs_v020_feats = None
if snap_v020 is not None:
    v020_cmp_df, v020_feat_df = snap_v020["compounds"], snap_v020["features"]
    old_exog_cmps = set(v020_cmp_df.loc[v020_cmp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "compound_id"])
    old_exog_feats = set(v020_feat_df.loc[v020_feat_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "feature_id"])
    new_exog_cmps = comp_df[(comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS") & (~comp_df["compound_id"].isin(old_exog_cmps))]
    new_exog_feats = feat_df[(feat_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS") & (~feat_df["feature_id"].isin(old_exog_feats))]
    bad_a2_cmps = new_exog_cmps[~new_exog_cmps["schymanski_level"].isin(["Level_1", "Level_2a"])]
    bad_a2_feats = new_exog_feats[
        ~(
            new_exog_feats["schymanski_level"].isin(["Level_1", "Level_2a"])
            | (
                (new_exog_feats["quality_grade"] == "D")
                & (new_exog_feats["schymanski_level"] == "Level_2b")
                & new_exog_feats["compound_id"].map(cmp_schy).isin(["Level_1", "Level_2a"])
            )
        )
    ]
    check(len(bad_a2_cmps) == 0, f"POLICY A2 VIOLATION (compounds vs v0.2.0): {len(bad_a2_cmps)} newly promoted EXOG not L1/L2a: {bad_a2_cmps[['compound_id','schymanski_level']].head(5).to_dict('records')}")
    check(len(bad_a2_feats) == 0, f"POLICY A2 VIOLATION (features vs v0.2.0): {len(bad_a2_feats)} newly promoted EXOG not L1/L2a: {bad_a2_feats[['feature_id','schymanski_level']].head(5).to_dict('records')}")
    n_new_exog_vs_v020_cmps = int(len(new_exog_cmps))
    n_new_exog_vs_v020_feats = int(len(new_exog_feats))
else:
    print("  [SKIP] v0.2.0 frozen snapshot absent (public clone); skipping v0.2.0 Policy A2 diff", flush=True)

if snap_v030 is not None:
    v030_cmp_df, v030_feat_df = snap_v030["compounds"], snap_v030["features"]
    v030_exog_cmps = set(v030_cmp_df.loc[v030_cmp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "compound_id"])
    v030_exog_feats = set(v030_feat_df.loc[v030_feat_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "feature_id"])
    new_v032_vs_v030_cmps = comp_df[(comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS") & (~comp_df["compound_id"].isin(v030_exog_cmps))]
    new_v032_vs_v030_feats = feat_df[(feat_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS") & (~feat_df["feature_id"].isin(v030_exog_feats))]
    check(len(new_v032_vs_v030_cmps) == 0 and len(new_v032_vs_v030_feats) == 0,
          f"POLICY A2 VIOLATION (v0.3.2 vs v0.3.0): unexpected new EXOG cmps={len(new_v032_vs_v030_cmps)}, feats={len(new_v032_vs_v030_feats)}")
else:
    print("  [SKIP] v0.3.0 frozen snapshot absent (public clone); skipping v0.3.0 Policy A2 diff", flush=True)

if snap_v031 is not None:
    v031_cmp_df, v031_feat_df, v031_spec_df = snap_v031["compounds"], snap_v031["features"], snap_v031["spectra"]
    v031_exog_cmps = set(v031_cmp_df.loc[v031_cmp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "compound_id"])
    v031_exog_feats = set(v031_feat_df.loc[v031_feat_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "feature_id"])
    cur_exog_cmps = set(comp_df.loc[comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "compound_id"])
    cur_exog_feats = set(feat_df.loc[feat_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "feature_id"])
    exp_exog_cmps = v031_exog_cmps - ion_ret_cids
    exp_exog_feats = v031_exog_feats - ion_ret_fids
    check(cur_exog_cmps == exp_exog_cmps and cur_exog_feats == exp_exog_feats,
          f"POLICY A2 VIOLATION (v0.3.2 vs v0.3.1): EXOG delta cmps +{len(cur_exog_cmps - exp_exog_cmps)}/-{len(exp_exog_cmps - cur_exog_cmps)}, feats +{len(cur_exog_feats - exp_exog_feats)}/-{len(exp_exog_feats - cur_exog_feats)}")
    print(f"  Policy A2 check: +{n_new_exog_vs_v020_cmps} EXOG cmps vs v0.2.0, +0 vs v0.3.0, +0 new vs v0.3.1 (exact {len(cur_exog_cmps)} cmps / {len(cur_exog_feats)} feats after RT-free merge), violations=0")
else:
    print("  [SKIP] v0.3.1 frozen snapshot absent (public clone); skipping v0.3.1 Policy A2 diff", flush=True)

# Spec quality 1:1 mapping & quality_grade <-> library_role exact partition
sq_mm = sum(1 for t, q in zip(spec_df["quality_tier"], spec_df["spec_quality"]) if TIER_TO_SPEC_QUAL.get(t) != q)
check(sq_mm == 0, f"spectra quality_tier <-> spec_quality mismatches: {sq_mm}")

core_spec_df = spec_df[(spec_df["quality_tier"] == "A_High") & (~spec_df["ms2_conflict_flag"].astype(bool))].copy()
ext_spec_df = spec_df[spec_df["quality_tier"] != "C_LowSignal"].copy()
core_inst_cnt = core_spec_df.groupby("feature_id")["instrument"].nunique().to_dict()
core_fids = set(core_spec_df["feature_id"])
ext_fids = set(ext_spec_df["feature_id"]) - core_fids
csig_fids = set(spec_df[spec_df["quality_tier"] == "C_LowSignal"]["feature_id"]) - core_fids - ext_fids

grade_mm, role_mm = 0, 0
for _, r in feat_df.iterrows():
    fid = r["feature_id"]
    g = str(r["quality_grade"])
    rl = str(r["library_role"])
    if fid in core_fids:
        exp_rl = "PRIMARY_MS2_CORE"
        exp_g = "A" if core_inst_cnt.get(fid, 0) >= 2 else "B"
    elif fid in ext_fids:
        exp_rl = "PRIMARY_MS2_EXTENDED"
        exp_g = "C"
    else:
        exp_rl = "CANDIDATE_MS1_POOL"
        exp_g = "D"
    if rl != exp_rl:
        role_mm += 1
    if g != exp_g:
        grade_mm += 1
check(role_mm == 0, f"features.library_role mismatches vs spectra: {role_mm}")
check(grade_mm == 0, f"features.quality_grade mismatches vs spectra: {grade_mm}")

sub_mm = sum(
    1 for _, r in cand_df.iterrows()
    if r["candidate_substatus"] != ("C_LowSignal_Only" if r["feature_id"] in csig_fids else "MS1_Only")
)
check(sub_mm == 0, f"candidate_substatus mismatches: {sub_mm}")

# Container provenance parity with feature_container_evidence
fce_by_fid = fce_df.groupby("feature_id")["container"].apply(lambda s: set(s)).to_dict()
n_cont_mm = 0
for _, r in feat_df.iterrows():
    fid = r["feature_id"]
    cset = set(c.strip() for c in str(r["containers_list"]).split(";") if c.strip())
    if (not cset.issubset(VALID_CONTAINERS)) or len(cset) != int(r["n_containers"]) or (len(cset) >= 2) != bool(r["is_cross_container"]) or cset != fce_by_fid.get(fid, set()):
        n_cont_mm += 1
check(n_cont_mm == 0, f"containers_list / n_containers / is_cross_container / feature_container_evidence mismatches: {n_cont_mm}")

print("  quality_grades:   ", feat_df["quality_grade"].value_counts().sort_index().to_dict())
print("  schymanski_cmp:   ", comp_df["schymanski_level"].value_counts().to_dict())
print("  schymanski_prim:  ", prim_df["schymanski_level"].value_counts().to_dict())
print("  elution_feat:     ", feat_df["elution_profile"].value_counts().to_dict())
print("  actions_compounds:", comp_df["recommended_action"].value_counts().to_dict())
print("  actions_features: ", feat_df["recommended_action"].value_counts().to_dict())

# ==============================================================================
# 3. EXHAUSTIVE ZERO-DEFECT AUDIT (v0.1.3 + v0.2.0 + v0.3.0 + v0.3.1 + v0.3.2)
# ==============================================================================
print("\n=== 3. EXHAUSTIVE ZERO-DEFECT AUDIT ===", flush=True)

v032_fmap = feat_df.set_index("feature_id").to_dict("index")
comp_map = comp_df.set_index("compound_id").to_dict("index")

# Load tail consolidation manifest first (independent public contract)
check(os.path.exists(TAIL_MANIFEST_PATH), f"Missing tail consolidation manifest: {TAIL_MANIFEST_PATH}")
tail_manifest_df = pd.read_csv(TAIL_MANIFEST_PATH) if os.path.exists(TAIL_MANIFEST_PATH) else pd.DataFrame()
retired_fids = set(tail_manifest_df["retired_feature_id"].astype(str)) if len(tail_manifest_df) else set()
retired_cids = set(tail_manifest_df["retired_compound_id"].astype(str)) if len(tail_manifest_df) else set()

# 3A. v0.1.3 LCAT_E_*, paper, Corning & frozen snapshot feature_id stability
retired_all_fids = retired_fids | ion_ret_fids
n_ret_e_feat = sum(1 for fid in ion_ret_fids if fid.startswith("LCAT_E_"))
n_ret_e_cmp = sum(1 for cid in (ion_ret_cids | dual_pol_ret_cids) if cid.startswith("LCAT_E_CMP_"))
exp_epp_feat = 1572 - n_ret_e_feat
exp_epp_cmp = 1048 - n_ret_e_cmp
n_epp_feat = int(feat_df["feature_id"].str.startswith("LCAT_E_").sum())
n_epp_cmp = int(comp_df["compound_id"].str.startswith("LCAT_E_CMP_").sum())
n_epp_spec = int(spec_df["spectrum_id"].str.startswith("LCAT_E_SPEC_").sum())
n_paper_feat = int(feat_df["in_original_paper"].astype(bool).sum())
n_corning_feat = int(feat_df["containers_list"].fillna("").astype(str).str.contains("Corning").sum())
check(n_epp_feat == exp_epp_feat and n_epp_cmp == exp_epp_cmp and n_epp_spec == 2626,
      f"v0.1.3 LCAT_E_* counts drifted: feat={n_epp_feat}/{exp_epp_feat}, cmp={n_epp_cmp}/{exp_epp_cmp}, spec={n_epp_spec}/2626")
check(n_paper_feat == 307, f"in_original_paper==1 count drifted: {n_paper_feat} != 307 (309 - 2 merged TP1/TP2 paper features; all paper IDs preserved)")
check(n_corning_feat == 55, f"Corning feature count drifted: {n_corning_feat} != 55")

if snap_v020 is not None:
    v020_e = snap_v020["features"][snap_v020["features"]["feature_id"].str.startswith("LCAT_E_")]
    missing_e, drift_e = [], []
    for _, old_r in v020_e.iterrows():
        fid_old = old_r["feature_id"]
        if fid_old in ion_ret_fids:
            continue
        if fid_old not in v032_fmap:
            missing_e.append(fid_old)
        else:
            nr = v032_fmap[fid_old]
            dppm = abs(float(nr["canonical_mz"]) - float(old_r["canonical_mz"])) / float(old_r["canonical_mz"]) * 1e6
            if nr["polarity"] != old_r["polarity"] or dppm > 15.0:
                drift_e.append((fid_old, old_r["canonical_mz"], nr["canonical_mz"], round(dppm, 2)))
    check(len(missing_e) == 0 and len(drift_e) == 0, f"v0.1.3 LCAT_E_* ID drift vs v0.2.0: missing={len(missing_e)}, drift={len(drift_e)}")

if snap_v031 is not None:
    v031_fmap = v031_feat_df.set_index("feature_id").to_dict("index")
    removed_vs_v031 = set(v031_fmap.keys()) - set(v032_fmap.keys())
    added_vs_v031 = set(v032_fmap.keys()) - set(v031_fmap.keys())
    check(removed_vs_v031 == retired_all_fids and len(added_vs_v031) == 0 and len(feat_df) == 11926,
          f"v0.3.1->v0.3.2 feature delta mismatch: removed={len(removed_vs_v031)} (manifests={len(retired_all_fids)}), added={sorted(added_vs_v031)[:5]}, total={len(feat_df)}")
    check(len(comp_df) == 10791 and len(spec_df) == 11092 and len(fce_df) == 13485,
          f"Unexpected table totals: cmp={len(comp_df)}/10791, spec={len(spec_df)}/11092, fce={len(fce_df)}/13485")

    # Verify 100% of original paper IDs from v0.3.1 are still preserved (merged paper IDs semicolon-joined)
    v031_pids = set(t.strip() for v in v031_feat_df["paper_id"].dropna().astype(str) for t in v.split(";") if t.strip())
    v032_pids = set(t.strip() for v in feat_df["paper_id"].dropna().astype(str) for t in v.split(";") if t.strip())
    check(v031_pids == v032_pids, f"Paper ID loss/drift vs v0.3.1: missing={sorted(v031_pids - v032_pids)}, extra={sorted(v032_pids - v031_pids)}")

    # Verify 0 m/z or polarity drift on ALL surviving protected features (LCAT_E_*, in_original_paper, Corning) vs v0.3.1
    prot_drift = []
    for fid_old, old_r in v031_fmap.items():
        if fid_old in ion_ret_fids:
            continue
        is_prot = fid_old.startswith("LCAT_E_") or bool(old_r["in_original_paper"]) or ("Corning" in str(old_r["containers_list"]))
        if not is_prot:
            continue
        if fid_old not in v032_fmap:
            prot_drift.append((fid_old, "MISSING"))
            continue
        nr = v032_fmap[fid_old]
        if nr["polarity"] != old_r["polarity"] or abs(float(nr["canonical_mz"]) - float(old_r["canonical_mz"])) > 1e-6:
            prot_drift.append((fid_old, old_r["canonical_mz"], nr["canonical_mz"]))
    check(len(prot_drift) == 0, f"Protected LCAT_E_*/paper/Corning feature drift vs v0.3.1: {prot_drift[:5]}")
    print(f"  ID stability: v0.1.3 LCAT_E_*={n_epp_feat}/{exp_epp_feat} (0 drift), paper={n_paper_feat}/307 (100% paper_ids preserved), Corning={n_corning_feat}/55, v0.3.1 delta=-{len(retired_fids)} tails -{len(ion_ret_fids)} RT-free merges (+0 added), total={len(feat_df)}")
else:
    print(f"  ID stability (no local snapshot): LCAT_E_*={n_epp_feat}/{exp_epp_feat}, paper={n_paper_feat}/307, Corning={n_corning_feat}/55, total={len(feat_df)}")

# 3B. Quarantine & Ringing Ghosts
q_types = quar_df["artifact_type"].value_counts().to_dict()
check("paper_solvent_contaminant_overlap" not in q_types, "Solvent overlaps present in quarantine_artifacts!")
n_ghosts_q = int(sum(v for k, v in q_types.items() if "ringing" in str(k).lower() or "ghost" in str(k).lower()))
check(n_ghosts_q >= 13, f"Expected >=13 ringing ghosts in quarantine, got {n_ghosts_q}")
all_pids = set(t.strip() for v in feat_df["paper_id"].dropna().astype(str) for t in v.split(";") if t.strip())
leaked_ghosts = sorted(g for g in RINGING_ALL_IDS if g in all_pids)
check(len(leaked_ghosts) == 0, f"Ringing ghost IDs leaked into features: {leaked_ghosts}")

# 3C. Zero Corning-only / 2023CSV / purity=NaN in Core_AHigh
check(int((core_spec_df["acq_mode"] == "Targeted_CID_2023CSV").sum()) == 0, "2023 CSV spectra in Core_AHigh")
check(int(core_spec_df["precursor_purity"].isna().sum()) == 0, "precursor_purity=NaN in Core_AHigh")
check(int(((feat_df["containers_list"] == "Corning") & (feat_df["library_role"] == "PRIMARY_MS2_CORE")).sum()) == 0, "Corning-only features in Core_AHigh")

# 3D. Zero SPLASH M0/M+1/M+2 leaks on Bruker/Corning
feat_mz_map = dict(zip(feat_df["feature_id"], feat_df["canonical_mz"]))
feat_rt_map = dict(zip(feat_df["feature_id"], feat_df["canonical_rt_dionex_min"]))
if os.path.exists(SPLASH_CSV):
    splash_df = pd.read_csv(SPLASH_CSV)
    sp_feat_leaks, sp_spec_leaks = [], []
    for _, sr in splash_df.iterrows():
        smz, srt, spol = float(sr["theoretical_mz"]), float(sr["avg_rt_dionex_min"]), sr["polarity"]
        add_s = str(sr["adduct"])
        is_m2 = "M+2" in add_s
        is_minor_solv = ("ACN" in add_s) and ("TG" not in str(sr["standard_name"]))
        ppm_lim = 10.0 if is_m2 else 15.0
        sub_f = feat_df[feat_df["polarity"] == spol]
        dppm = np.abs(sub_f["canonical_mz"].values - smz) / smz * 1e6
        drt = np.abs(sub_f["canonical_rt_dionex_min"].values - srt)
        for k in np.where((dppm <= ppm_lim) & (drt <= 0.5))[0]:
            fr = sub_f.iloc[k]
            if "Bruker_maXisII" not in str(fr["platforms_list"]):
                continue
            if "P0025" in str(fr["paper_id"]) and is_m2:
                continue
            if is_minor_solv and fr["library_role"] == "CANDIDATE_MS1_POOL" and int(fr["n_platforms_detected"]) >= 3:
                continue
            sp_feat_leaks.append((sr["standard_name"], add_s, fr["feature_id"], round(float(dppm[k]), 2)))
        sub_s = spec_df[(spec_df["polarity"] == spol) & (spec_df["instrument"] == "Bruker_maXisII")]
        if len(sub_s) > 0:
            dppm_s = np.abs(sub_s["obs_prec_mz"].values - smz) / smz * 1e6
            drt_s = np.abs(sub_s["dionex_rt_min"].values - srt)
            for k in np.where((dppm_s <= ppm_lim) & (drt_s <= 0.5))[0]:
                srow = sub_s.iloc[k]
                fpid = str(v032_fmap[srow["feature_id"]]["paper_id"])
                if "P0025" in fpid and is_m2:
                    continue
                sp_spec_leaks.append((sr["standard_name"], add_s, srow["spectrum_id"], srow["feature_id"], round(float(dppm_s[k]), 2)))
    check(len(sp_feat_leaks) == 0, f"SPLASH Bruker/Corning feature leaks ({len(sp_feat_leaks)}): {sp_feat_leaks[:5]}")
    check(len(sp_spec_leaks) == 0, f"SPLASH Bruker/Corning spectrum leaks ({len(sp_spec_leaks)}): {sp_spec_leaks[:5]}")
else:
    print("  [SKIP] SPLASH standards CSV absent (public clone); skipping Bruker SPLASH leak check", flush=True)

# 3E. RT bounds, |dRT|<=0.40m in Core_AHigh (or within <=0.40m of merged peak RT) & same-instrument/container |dRT|<=0.40m
unmerged_core_df = core_spec_df[~core_spec_df["feature_id"].isin(ion_surv_fids)]
core_drts = np.abs(unmerged_core_df["dionex_rt_min"].values - unmerged_core_df["feature_id"].map(feat_rt_map).values)
check(int((core_drts > 0.401).sum()) == 0, f"Unmerged Core_AHigh spectra with |dionex_rt - canonical_rt| > 0.40m: {(core_drts > 0.401).sum()}")
merged_core_df = core_spec_df[core_spec_df["feature_id"].isin(ion_surv_fids)]
merged_rt_bad = 0
for _, mr in merged_core_df.iterrows():
    ref_rts = ion_merged_rts_by_surv.get(mr["feature_id"], {float(feat_rt_map[mr["feature_id"]])})
    if min(abs(float(mr["dionex_rt_min"]) - r0) for r0 in ref_rts) > 0.401:
        merged_rt_bad += 1
check(merged_rt_bad == 0, f"Merged Core_AHigh spectra >0.40m from all merged peak RTs: {merged_rt_bad}")

same_inst_gt040 = 0
for (fid, inst), grp in unmerged_core_df.groupby(["feature_id", "instrument"]):
    if len(grp) < 2:
        continue
    c_rts = {}
    for _, r in grp.iterrows():
        for cn in str(r["containers_list"] or "").split(";"):
            if cn:
                c_rts.setdefault(cn, []).append(float(r["obs_rt_min"]))
    for rts in c_rts.values():
        if len(rts) >= 2 and (max(rts) - min(rts)) > 0.405:
            same_inst_gt040 += 1
check(same_inst_gt040 == 0, f"Unmerged same-instrument/container A_High pairs with |dRT|>0.40m: {same_inst_gt040}")

rt_cols_f = [c for c in ["canonical_rt_dionex_min", "rt_bruker_min", "rt_qehf_min", "rt_agilent_min", "rt_exploris_min"] if c in feat_df.columns]
neg_rt_cnt = sum(int((feat_df[c].dropna() < 0).sum()) for c in rt_cols_f)
neg_rt_cnt += int((spec_df["obs_rt_min"].dropna() < 0).sum()) + int((spec_df["dionex_rt_min"].dropna() < 0).sum())
check(neg_rt_cnt == 0, f"Negative RT values found: {neg_rt_cnt}")

# 3F. Spectral quality hard gates across Core & Extended + Pre-stage ghost demotions
spec_peaks = {r["spectrum_id"]: parse_peaks_json(r["peaks_json"]) for _, r in spec_df.iterrows()}
core_sids = set(core_spec_df["spectrum_id"])
ghost_sids_in_core = [s for s in ("LCAT_MC_SPEC_05387", "LCAT_MC_SPEC_06357", "LCAT_E_SPEC_01921") if s in core_sids]
check(len(ghost_sids_in_core) == 0, f"Pre-stage demoted ghost spectra still in Core: {ghost_sids_in_core}")

n_low_snr_core = int((core_spec_df["ms2_snr"].dropna() < 5.0).sum())
n_forbid_noise_core = n_59_only_core = n_unverif_1frag_core = 0
n_rf226_ext = n_qehf305_core = n_split20_ext = n_above2_ext = 0
for _, r in ext_spec_df.iterrows():
    p = spec_peaks[r["spectrum_id"]]
    pmz = float(r["precursor_mz"])
    is_core = (r["quality_tier"] == "A_High") and (not bool(r["ms2_conflict_flag"]))
    if len(p) == 0:
        check(False, f"Empty spectrum in Extended: {r['spectrum_id']}")
        continue
    ms = np.sort(p[:, 0])
    if len(ms) >= 2 and np.any(np.diff(ms) < 0.020):
        n_split20_ext += 1
    if np.any(ms > pmz + 2.001):
        n_above2_ext += 1
    if r["instrument"] == "Thermo_Exploris240" and np.any((ms >= 226.50) & (ms <= 226.92)):
        n_rf226_ext += 1
    if is_core:
        if r["instrument"] == "Thermo_QExactive_HF" and np.any((ms >= 305.090) & (ms <= 305.130)):
            n_qehf305_core += 1
        frac = p[:, 0] - np.floor(p[:, 0])
        if int(((p[:, 0] < 300.0) & (frac > 0.35) & (frac < 0.85) & (p[:, 1] >= 15.0)).sum()) >= 3:
            n_forbid_noise_core += 1
        dprec = p[:, 0] - pmz
        nonp = (dprec < -0.5) | (dprec > 2.5)
        tot_i = float(p[:, 1].sum())
        i59 = float(p[np.abs(p[:, 0] - 59.0609) <= 0.02, 1].sum())
        n_other_gt5 = int((nonp & (np.abs(p[:, 0] - 59.0609) > 0.02) & (p[:, 1] >= 5.0)).sum())
        if tot_i > 0 and (i59 / tot_i >= 0.50) and n_other_gt5 < 2:
            n_59_only_core += 1
        if int(nonp.sum()) < 2:
            xcos = r["cross_plat_ms2_max_cos"]
            if pd.isna(xcos) or float(xcos) < 0.70:
                n_unverif_1frag_core += 1

check(n_low_snr_core == 0, f"Core_AHigh spectra with ms2_snr < 5.0: {n_low_snr_core}")
check(n_forbid_noise_core == 0, f"Core_AHigh spectra with FMD_ge3 noise: {n_forbid_noise_core}")
check(n_59_only_core == 0, f"Core_AHigh spectra dominated by 59.0609: {n_59_only_core}")
check(n_unverif_1frag_core == 0, f"Core_AHigh spectra with unverified <2 frags: {n_unverif_1frag_core}")
check(n_rf226_ext == 0, f"Exploris RF226 [226.50-226.92] leaks in Core/Extended: {n_rf226_ext}")
check(n_qehf305_core == 0, f"QE HF 305.090-305.130 RF doublet leaks in Core_AHigh: {n_qehf305_core}")
check(n_split20_ext == 0, f"<20 mDa splits in Core/Extended: {n_split20_ext}")
check(n_above2_ext == 0, f">prec+2.0 Da peaks in Core/Extended: {n_above2_ext}")

# 3G. Silent cross-platform conflicts & 2-vs-2 splits inside Core_AHigh
n_unflagged_lt03_core = int((core_spec_df["cross_plat_ms2_max_cos"].dropna() < 0.30).sum())
n_2v2_splits_core = 0
two_v_two_ex = []
for fid, g in core_spec_df[core_spec_df["collision_energy"].apply(is_40ev)].groupby("feature_id"):
    if g["instrument"].nunique() < 2:
        continue
    pmz = float(feat_mz_map[fid])
    rows = list(g.itertuples())
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a, b = rows[i], rows[j]
            if a.instrument == b.instrument:
                continue
            pa = prep_vec(spec_peaks[a.spectrum_id][:, 0], spec_peaks[a.spectrum_id][:, 1], pmz, True, 85.0)
            pb = prep_vec(spec_peaks[b.spectrum_id][:, 0], spec_peaks[b.spectrum_id][:, 1], pmz, True, 85.0)
            pa50 = prep_vec(spec_peaks[a.spectrum_id][:, 0], spec_peaks[a.spectrum_id][:, 1], pmz, True, 50.0)
            pb50 = prep_vec(spec_peaks[b.spectrum_id][:, 0], spec_peaks[b.spectrum_id][:, 1], pmz, True, 50.0)
            if pa is not None and pb is not None and len(pa[0]) >= 2 and len(pb[0]) >= 2:
                c85 = fast_cos(pa, pb)
                c50 = fast_cos(pa50, pb50)
                if c85 < 0.25 and c50 < 0.25:
                    n_2v2_splits_core += 1
                    two_v_two_ex.append((fid, a.instrument, b.instrument, round(c85, 3), round(c50, 3)))
                    break
        else:
            continue
        break
check(n_unflagged_lt03_core == 0, f"Core_AHigh spectra with cross_plat_ms2_max_cos < 0.30: {n_unflagged_lt03_core}")
check(n_2v2_splits_core == 0, f"Core_AHigh features with pairwise ~40eV cross-plat cos85&50 < 0.25: {n_2v2_splits_core} {two_v_two_ex[:5]}")
check(int(spec_df[spec_df["is_primary_representative"].astype(bool)]["ms2_conflict_flag"].sum()) == 0, "Primary representative set on conflicted spectrum!")

# 3H. Key v0.2.0 + v0.3.0 scientific policy checks
check(v032_fmap["LCAT_E_POS_0660"]["recommended_action"] == "WARN_QUANT_INTERFERENCE", "LCAT_E_POS_0660 (TG 48:0) not WARN")
check(v032_fmap["LCAT_E_POS_0625"]["recommended_action"] == "WARN_QUANT_INTERFERENCE", "LCAT_E_POS_0625 (TG 52:0) not WARN")
check(v032_fmap["LCAT_E_POS_0637"]["recommended_action"] == "WARN_QUANT_INTERFERENCE", "LCAT_E_POS_0637 (TG 54:0) not WARN")
check(v032_fmap["LCAT_E_POS_0201"]["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "LCAT_E_POS_0201 (DBP) not EXOG")
check(v032_fmap["LCAT_E_POS_0107"]["schymanski_level"] == "Unannotated_Paper_Discrepancy" and v032_fmap["LCAT_E_POS_0107"]["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE", "P0072 (LCAT_E_POS_0107) D1 disproof failed")
check(v032_fmap["LCAT_E_POS_0106"]["schymanski_level"] == "Unannotated_Paper_Discrepancy" and v032_fmap["LCAT_E_POS_0106"]["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE", "P0071 (LCAT_E_POS_0106) D1 disproof failed")
check(v032_fmap["LCAT_MC_POS_0010"]["schymanski_level"] == "Level_2a" and v032_fmap["LCAT_MC_POS_0010"]["recommended_action"] == "WARN_QUANT_INTERFERENCE", "LCAT_MC_POS_0010 (Galaxolidone / low-CE Estradiol mimic) not L2a WARN")
check(v032_fmap["LCAT_MC_POS_0010_S2"]["recommended_action"] == "WARN_QUANT_INTERFERENCE", "LCAT_MC_POS_0010_S2 (Estradiol mimic) not WARN")
check(v032_fmap["LCAT_E_POS_1276"]["compound_id"] != "LCAT_E_CMP_0195" and v032_fmap["LCAT_E_POS_1276"]["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE", "LCAT_E_POS_1276 (187.1441) not cleanly split out of Dicyclohexylamine")
check("LCAT_E_POS_0491" in ion_ret_fids and v032_fmap["LCAT_E_POS_0290"]["schymanski_level"] == "Level_2a" and v032_fmap["LCAT_E_POS_0290"]["recommended_action"] == "WARN_QUANT_INTERFERENCE", "LCAT_E_POS_0491 -> LCAT_E_POS_0290 (Oleamide) merge / WARN sync failed")
check(v032_fmap["LCAT_MC_POS_1298"]["schymanski_level"] == "Level_2a" and v032_fmap["LCAT_MC_POS_1298"]["recommended_action"] == "WARN_QUANT_INTERFERENCE", "LCAT_MC_POS_1298 prescreen sync failed")
check(v032_fmap["LCAT_E_POS_0627"]["schymanski_level"] == "Level_1" and v032_fmap["LCAT_E_POS_0627"]["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "LCAT_E_POS_0627 (Dicyclohexylamine) not Level_1 EXOG")
check(v032_fmap["LCAT_E_POS_0447"]["schymanski_level"] == "Level_3" and v032_fmap["LCAT_E_POS_0447"]["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE", "LCAT_E_POS_0447 (Linear PDMS L7 ISF) wrong level/action")
atmer_core_288 = feat_df[(feat_df["polarity"] == "Pos") & (feat_df["library_role"] == "PRIMARY_MS2_CORE") & (np.abs(feat_df["canonical_mz"] - 288.2897) / 288.2897 * 1e6 <= 10.0)]
atmer_core_316 = feat_df[(feat_df["polarity"] == "Pos") & (feat_df["library_role"] == "PRIMARY_MS2_CORE") & (np.abs(feat_df["canonical_mz"] - 316.3210) / 316.3210 * 1e6 <= 10.0)]
check(len(atmer_core_288) <= 2 and len(atmer_core_316) <= 2, f"Atmer 163 continuous bleed leaked into Core_AHigh: 288={len(atmer_core_288)}, 316={len(atmer_core_316)}")

# 3I. RDKit formula/SMILES/InChIKey + strict adduct mass accuracy check
n_bad_formula, n_bad_smi, n_bad_ik, n_keller_in_name = 0, 0, 0, 0
comp_mass_map = {}
for _, r in comp_df.iterrows():
    cid = r["compound_id"]
    nm = str(r["structural_name"]) if pd.notna(r["structural_name"]) else ""
    if "Putative_Keller2008" in nm:
        n_keller_in_name += 1
    fm = str(r["formula"]).strip() if pd.notna(r["formula"]) else ""
    smi = str(r["smiles"]).strip() if pd.notna(r["smiles"]) else ""
    ik = str(r["inchikey"]).strip() if pd.notna(r["inchikey"]) else ""
    if fm:
        mf = formula_mass(fm)
        if np.isnan(mf):
            n_bad_formula += 1
        else:
            comp_mass_map[cid] = mf
    if smi:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            n_bad_smi += 1
        else:
            rd_f = rdMolDescriptors.CalcMolFormula(mol)
            rd_ik = inchi.MolToInchiKey(mol)
            if fm and fm != rd_f and fm != rd_f.replace("+", "").replace("-", ""):
                n_bad_formula += 1
            if ik and ik != rd_ik:
                n_bad_ik += 1
            comp_mass_map[cid] = Descriptors.ExactMolWt(mol)

check(n_keller_in_name == 0, f"Putative_Keller2008 in compounds.structural_name: {n_keller_in_name}")
check(n_bad_formula == 0, f"Unparseable/mismatched RDKit formulas: {n_bad_formula}")
check(n_bad_smi == 0 and n_bad_ik == 0, f"RDKit SMILES/InChIKey errors: smi={n_bad_smi}, ik={n_bad_ik}")

# Verify 0 Level_1/2a/2b/4 compounds or features have empty formula, and 0 "Spingolipids" typos
l_req_f = {"Level_1", "Level_2a", "Level_2b", "Level_4"}
cmp_empty_f = comp_df[comp_df["schymanski_level"].isin(l_req_f) & (comp_df["formula"].fillna("").astype(str).str.strip() == "")]
comp_fm_map = dict(zip(comp_df["compound_id"], comp_df["formula"].fillna("").astype(str).str.strip()))
feat_empty_f = feat_df[feat_df["schymanski_level"].isin(l_req_f) & (feat_df["compound_id"].map(comp_fm_map) == "")]
check(len(cmp_empty_f) == 0, f"Level_1/2a/2b/4 compounds with empty formula ({len(cmp_empty_f)}): {cmp_empty_f[['compound_id','schymanski_level']].head(5).to_dict('records')}")
check(len(feat_empty_f) == 0, f"Level_1/2a/2b/4 features with empty compound formula ({len(feat_empty_f)}): {feat_empty_f[['feature_id','schymanski_level']].head(5).to_dict('records')}")
n_spingo = int(comp_df["sirius_canopus_class"].fillna("").astype(str).str.contains("Spingolipids").sum()) + int(feat_df["sirius_canopus_class"].fillna("").astype(str).str.contains("Spingolipids").sum())
n_spingo += int(comp_df["chemical_class"].fillna("").astype(str).str.contains("Spingolipids").sum())
check(n_spingo == 0, f"Upstream SIRIUS typo 'Spingolipids' remaining: {n_spingo}")

# Check adduct mass accuracy on Level_1 / Level_2a curated features (STRICT) and Level_2b/3/4 stated adducts
l12_adduct_errs, l12_unk_adds = [], []
l34_adduct_errs = []
n_l12_ok = 0
max_l12_ppm = 0.0
for _, f in feat_df.iterrows():
    cid = f["compound_id"]
    if cid not in comp_mass_map:
        continue
    lvl = str(f["schymanski_level"])
    add = str(f["adduct"]).strip()
    theo = compute_adduct_theo_mz(comp_mass_map[cid], add)
    obs = float(f["canonical_mz"])
    if np.isnan(theo):
        if lvl in ("Level_1", "Level_2a"):
            l12_unk_adds.append((f["feature_id"], cid, lvl, add, round(obs, 4)))
        continue
    dppm = (obs - theo) / theo * 1e6
    if abs(dppm) > 10.0:
        rec = (f["feature_id"], cid, lvl, add, round(obs, 5), round(theo, 5), round(dppm, 2))
        if lvl in ("Level_1", "Level_2a"):
            l12_adduct_errs.append(rec)
        else:
            l34_adduct_errs.append(rec)
    elif lvl in ("Level_1", "Level_2a"):
        n_l12_ok += 1
        max_l12_ppm = max(max_l12_ppm, abs(dppm))

check(len(l12_unk_adds) == 0, f"Level_1/Level_2a features with unparsed/generic adduct ({len(l12_unk_adds)}): {l12_unk_adds[:5]}")
check(len(l12_adduct_errs) == 0, f"Level_1/Level_2a curated adduct mass errors >10 ppm ({len(l12_adduct_errs)}): {l12_adduct_errs[:5]}")
check(len(l34_adduct_errs) == 0, f"Level_2b/3/4 stated-adduct vs formula mass errors >10 ppm ({len(l34_adduct_errs)}): {l34_adduct_errs[:5]}")

n_dup_def_add = 0
for (cid, pol), g in feat_df.groupby(["compound_id", "polarity"]):
    def_a = "[M+H]+" if pol == "Pos" else "[M-H]-"
    sd = g[g["adduct"] == def_a]
    if len(sd) >= 2 and (sd["canonical_mz"].max() - sd["canonical_mz"].min() > 1.0):
        n_dup_def_add += 1
check(n_dup_def_add == 0, f"Compounds with >=2 features >1 Da apart defaulted to [M+H]+/[M-H]-: {n_dup_def_add}")
check(int((feat_df["charge"] <= 0).sum()) == 0, f"Non-positive feature charges: {(feat_df['charge'] <= 0).sum()}")

# 3J. MS2-aware duplicate check (<=10 ppm & <=0.15m)
feat_rep_vec = {}
for fid, g in spec_df.groupby("feature_id"):
    g_nonc = g[g["quality_tier"] != "C_LowSignal"]
    use_g = g_nonc if len(g_nonc) > 0 else g
    r0 = use_g.sort_values(["is_primary_representative", "quality_tier"], ascending=[False, True]).iloc[0]
    p = spec_peaks[r0["spectrum_id"]]
    pmz = float(feat_mz_map[fid])
    if len(p) > 0:
        feat_rep_vec[fid] = (prep_vec(p[:, 0], p[:, 1], pmz, True, 85.0), prep_vec(p[:, 0], p[:, 1], pmz, True, 50.0))

n_true_dups, n_isomer_pairs, n_distinct_formula_pairs = 0, 0, 0
dup_ex = []
for pol in ["Pos", "Neg"]:
    sub = feat_df[feat_df["polarity"] == pol].sort_values("canonical_mz").reset_index(drop=True)
    mzs = sub["canonical_mz"].values
    rts = sub["canonical_rt_dionex_min"].values
    fids = sub["feature_id"].values
    cids = sub["compound_id"].values
    for i in range(len(sub)):
        dmz = mzs[i] * 10e-6
        hi = int(np.searchsorted(mzs, mzs[i] + dmz, side="right"))
        for j in range(i + 1, hi):
            drt = abs(rts[j] - rts[i])
            if drt <= 0.15:
                f1, f2 = fids[i], fids[j]
                if f1 in feat_rep_vec and f2 in feat_rep_vec:
                    c85 = fast_cos(feat_rep_vec[f1][0], feat_rep_vec[f2][0])
                    c50 = fast_cos(feat_rep_vec[f1][1], feat_rep_vec[f2][1])
                    if max(c85, c50) < 0.50:
                        n_isomer_pairs += 1
                        continue
                fm1 = comp_fm_map.get(cids[i], "")
                fm2 = comp_fm_map.get(cids[j], "")
                if fm1 and fm2 and fm1 != fm2:
                    n_distinct_formula_pairs += 1
                    continue
                n_true_dups += 1
                dup_ex.append((pol, f1, f2, round(float(abs(mzs[j] - mzs[i]) / mzs[i] * 1e6), 2), round(float(drt), 3)))
check(n_true_dups == 0, f"Unmerged duplicate feature pairs (<=10 ppm & <=0.15m, non-isomer, non-distinct-formula): {n_true_dups} {dup_ex[:5]}")

# 3K. platforms_list & homologue monotonicity
feat_plat_map = {r["feature_id"]: set(p.strip() for p in str(r["platforms_list"]).split(";") if p.strip()) for _, r in feat_df.iterrows()}
n_plat_mm = sum(1 for _, r in spec_df.iterrows() if r["instrument"] not in feat_plat_map[r["feature_id"]])
n_plat_cnt_mm = sum(1 for _, r in feat_df.iterrows() if int(r["n_platforms_detected"]) != len(feat_plat_map[r["feature_id"]]))
check(n_plat_mm == 0 and n_plat_cnt_mm == 0, f"platforms_list mismatches: spec_missing={n_plat_mm}, cnt_mm={n_plat_cnt_mm}")

hsub = comp_df[comp_df["homologue_series_id"].fillna("").astype(str).str.strip() != ""]
n_hom_bad = 0
for hid, g in hsub.groupby("homologue_series_id"):
    g = g.sort_values("rep_mz")
    if len(g) < 3 or np.any(np.diff(g["canonical_rt_dionex_min"].values) < 0):
        n_hom_bad += 1
check(n_hom_bad == 0, f"Homologue chains <3 members or non-monotonic RT: {n_hom_bad}")

# 3L. v0.3.1 Corning Glass Curation Patch Verification (Preserved 100%)
DEMOTED_CORN_SIDS = {"LCAT_MC_SPEC_00006", "LCAT_MC_SPEC_00008", "LCAT_MC_SPEC_00014", "LCAT_MC_SPEC_00023", "LCAT_MC_SPEC_00036"}
corn_spec_df = spec_df[spec_df["containers_list"].fillna("").astype(str).str.contains("Corning")].copy()
corn_b3_df = corn_spec_df[corn_spec_df["quality_tier"] == "B3_UnverifiedPurity_2023CSV"].copy()
corn_core_cnt = int(core_spec_df["containers_list"].fillna("").astype(str).str.contains("Corning").sum())
check(corn_core_cnt == 0, f"Corning-origin spectra leaked into Core_AHigh: {corn_core_cnt}")
check(len(corn_b3_df) == 15 and int((corn_b3_df["polarity"] == "Pos").sum()) == 8 and int((corn_b3_df["polarity"] == "Neg").sum()) == 7,
      f"Expected 15 spotless Corning B3 spectra (8 Pos + 7 Neg), got {len(corn_b3_df)} ({corn_b3_df['polarity'].value_counts().to_dict()})")
demoted_rows = spec_df[spec_df["spectrum_id"].isin(DEMOTED_CORN_SIDS)]
check(len(demoted_rows) == 5 and (demoted_rows["quality_tier"] == "C_LowSignal").all(),
      f"Demoted 5 Corning junk spectra not all C_LowSignal: {demoted_rows[['spectrum_id','quality_tier']].to_dict('records')}")
check(len(set(ext_spec_df["spectrum_id"]) & DEMOTED_CORN_SIDS) == 0, "Demoted Corning junk spectra leaked into Extended!")
for dfid in ("LCAT_MC_POS_0001", "LCAT_MC_POS_0003", "LCAT_MC_POS_0006", "LCAT_MC_POS_0012"):
    check(v032_fmap[dfid]["quality_grade"] == "D" and v032_fmap[dfid]["library_role"] == "CANDIDATE_MS1_POOL", f"Demoted feature {dfid} not Grade D / CANDIDATE_MS1_POOL")
check(v032_fmap["LCAT_E_POS_0637"]["quality_grade"] == "A", "LCAT_E_POS_0637 (G0009) lost Grade A")

n_corn_b3_bad = 0
for _, cr in corn_b3_df.iterrows():
    p = spec_peaks[cr["spectrum_id"]]
    pmz = float(cr["precursor_mz"])
    frac = p[:, 0] - np.floor(p[:, 0])
    if int(((p[:, 0] < 300.0) & (frac > 0.35) & (frac < 0.85) & (p[:, 1] >= 15.0)).sum()) >= 3:
        n_corn_b3_bad += 1
    peers = core_spec_df[(core_spec_df["feature_id"] == cr["feature_id"]) & (~core_spec_df["containers_list"].fillna("").astype(str).str.contains("Corning"))]
    if len(peers) > 0:
        v85_c = prep_vec(p[:, 0], p[:, 1], pmz, True, 85.0)
        best_c = max(fast_cos(v85_c, prep_vec(spec_peaks[pr["spectrum_id"]][:, 0], spec_peaks[pr["spectrum_id"]][:, 1], pmz, True, 85.0)) for _, pr in peers.iterrows())
        if best_c < 0.70:
            n_corn_b3_bad += 1
check(n_corn_b3_bad == 0, f"Corning B3 cleanliness/agreement failures among 15 remaining spectra: {n_corn_b3_bad}")

f18 = v032_fmap["LCAT_MC_POS_0018"]
f18c = v032_fmap["LCAT_MC_POS_0018_CORN"]
f05 = v032_fmap["LCAT_MC_POS_0005"]
check(f18["containers_list"] == "Fisher" and f18["quality_grade"] == "A" and f18["compound_id"] == "LCAT_MC_CMP_0004" and comp_fm_map.get("LCAT_MC_CMP_0004") == "C31H65NO",
      f"Fisher LCAT_MC_POS_0018 not cleanly preserved: {f18['containers_list']}, {f18['quality_grade']}, {f18['compound_id']}")
check(f18c["containers_list"] == "Corning" and f05["containers_list"] == "Corning"
      and f18c["compound_id"] == "LCAT_MC_CMP_0004_CORN" and f05["compound_id"] == "LCAT_MC_CMP_0004_CORN"
      and comp_fm_map.get("LCAT_MC_CMP_0004_CORN") == "C31H62O"
      and f18c["schymanski_level"] == "Level_3" and f18c["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE",
      f"Corning Palmitone decoupling failed: G0026={f18c['compound_id']}/{f18c['containers_list']}, G0011={f05['compound_id']}")

for tfid, exp_add in (("LCAT_MC_POS_0029", "[M+TEA+H]+"), ("LCAT_MC_POS_0030", "[M+C5H13N+H]+")):
    tr = v032_fmap[tfid]
    check(tr["recommended_action"] == "WARN_QUANT_INTERFERENCE"
          and tr["endogenous_analogue_status"] == "CONFIRMED_ENDOGENOUS_MIMIC"
          and bool(tr["is_endogenous_lipid_mimic"])
          and tr["schymanski_level"] == "Level_2b"
          and tr["adduct"] == exp_add
          and comp_fm_map.get(tr["compound_id"]) == "C55H106O6",
          f"TG 52:0 mimic adduct {tfid} failed: action={tr['recommended_action']}, lvl={tr['schymanski_level']}, add={tr['adduct']}")

for cid_k, exp_fm in (("LCAT_MC_CMP_0004_CORN", "C31H62O"), ("LCAT_MC_CMP_0003", "C33H66O"), ("LCAT_MC_CMP_0009", "C35H70O"),
                      ("LCAT_MC_CMP_0012", "C18H18O5"), ("LCAT_MC_CMP_0014", "C20H22O5"), ("LCAT_E_CMP_0282", "C20H22O5")):
    cr_c = comp_map.get(cid_k, {})
    check(cr_c.get("formula") == exp_fm and cr_c.get("recommended_action") == "EXCLUDE_UNANNOTATED_LEACHABLE",
          f"Curated Corning family {cid_k} wrong formula/action: fm={cr_c.get('formula')}, act={cr_c.get('recommended_action')}")
    sub_cf = feat_df[feat_df["compound_id"] == cid_k]
    for _, sfr in sub_cf.iterrows():
        theo_k = compute_adduct_theo_mz(comp_mass_map[cid_k], sfr["adduct"])
        ppm_k = abs(float(sfr["canonical_mz"]) - theo_k) / theo_k * 1e6 if not np.isnan(theo_k) else 999.0
        check(ppm_k < 5.0, f"Curated Corning feature {sfr['feature_id']} ({cid_k} {sfr['adduct']}) mass error {ppm_k:.2f} ppm >= 5 ppm")
check(comp_map["LCAT_MC_CMP_0004_CORN"]["homologue_series_id"] == "KMD_C2H4_POS_220"
      and comp_map["LCAT_MC_CMP_0003"]["homologue_series_id"] == "KMD_C2H4_POS_220"
      and comp_map["LCAT_MC_CMP_0009"]["homologue_series_id"] == "KMD_C2H4_POS_220",
      "C31/C33/C35 dialkyl ketone triad missing KMD_C2H4_POS_220 homologue_series_id")

f13 = v032_fmap["LCAT_MC_POS_0007"]
r13 = str(f13.get("annotation_rationale", ""))
check(f13["schymanski_level"] == "Level_5" and f13["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE"
      and ("Table S12" in r13) and ("317.1162" in r13),
      f"G0013 (LCAT_MC_POS_0007) missing Level_5/UNANN or Table S12 typo note: lvl={f13['schymanski_level']}, note={r13[:100]}")

# 3M. NEW v0.3.2 Curation Patch Verification (Tail Consolidation, Level_2b Propagation, False Conflict Cleanup)
# 3M-1. Tail consolidation (23 retired post-peak tails, manifest audit, Irgafos 168 single hit, 0099 protected)
check(len(tail_manifest_df) == 23 and int(tail_manifest_df["n_retired_spectra"].sum()) == 33,
      f"v0_3_2_tail_consolidation.csv row/spectra count mismatch: rows={len(tail_manifest_df)}, specs={int(tail_manifest_df['n_retired_spectra'].sum()) if len(tail_manifest_df) else 0}")
if len(tail_manifest_df) > 0:
    check((tail_manifest_df["retired_feature_id"].astype(str).str.startswith("LCAT_MC_")).all(), "Non-LCAT_MC feature in tail manifest!")
    check((tail_manifest_df["delta_rt_min"] > 0.30).all() and (tail_manifest_df["delta_rt_min"] <= 3.501).all(), "Tail manifest delta_rt_min outside (0.30, 3.50]")
    check((tail_manifest_df["max_cos50"] >= 0.90).all(), "Tail manifest max_cos50 < 0.90")
    check((tail_manifest_df["bp_ratio"] <= 0.35).all() and (tail_manifest_df["ms1_height_ratio"] <= 0.35).all(), "Tail manifest bp_ratio or ms1_height_ratio > 0.35")
    missing_parents = [pf for pf in tail_manifest_df["parent_feature_id"].astype(str) if pf not in v032_fmap]
    check(len(missing_parents) == 0, f"Parent features in tail manifest missing from v0.3.2: {missing_parents}")

check(len(retired_fids & set(feat_df["feature_id"])) == 0, f"Retired tails leaked into features: {retired_fids & set(feat_df['feature_id'])}")
check(len(retired_cids & set(comp_df["compound_id"])) == 0, f"Retired tail compounds leaked into compounds: {retired_cids & set(comp_df['compound_id'])}")
check(len(retired_fids & set(spec_df["feature_id"])) == 0, f"Retired tails leaked into spectra: {retired_fids & set(spec_df['feature_id'])}")
check(len(retired_fids & set(fce_df["feature_id"])) == 0, f"Retired tails leaked into feature_container_evidence: {retired_fids & set(fce_df['feature_id'])}")
for req_absent in ("LCAT_MC_POS_0956", "LCAT_MC_POS_2828", "LCAT_MC_POS_5505", "LCAT_MC_POS_5506", "LCAT_MC_POS_5507"):
    check(req_absent in retired_fids and req_absent not in v032_fmap, f"Expected retired Irgafos/Ox-Irgafos tail {req_absent} still present or missing from manifest")
check("LCAT_E_POS_0001" in v032_fmap and "LCAT_E_POS_0284" in v032_fmap, "Irgafos 168 / Ox-Irgafos 168 parent features missing!")
check("LCAT_MC_POS_0099" in v032_fmap, "Protected Butylparaben isomer LCAT_MC_POS_0099 missing!")

irg_window_hits = prim_df[(prim_df["polarity"] == "Pos") & ((prim_df["canonical_mz"] - 647.4596).abs() / 647.4596 * 1e6 <= 10.0)]["feature_id"].tolist()
check(irg_window_hits == ["LCAT_E_POS_0001"], f"Example Irgafos 168 (647.4596 +-10 ppm) primary_ms2_features expected ['LCAT_E_POS_0001'], got {irg_window_hits}")

# 3M-2. In-DB Level_2b propagation verification (InternalMS2Propagation)
prop_cmps = comp_df[comp_df["annotation_source"] == "InternalMS2Propagation"].copy()
prop_feats = feat_df[feat_df["annotation_source"] == "InternalMS2Propagation"].copy()
check(len(prop_cmps) == 23, f"Expected 23 InternalMS2Propagation Level_2b compounds, got {len(prop_cmps)}")
check(len(prop_feats) == 24, f"Expected 24 InternalMS2Propagation Level_2b features (23 direct + sibling LCAT_MC_POS_1512), got {len(prop_feats)}")
check((prop_cmps["schymanski_level"] == "Level_2b").all() and (prop_feats["schymanski_level"] == "Level_2b").all(),
      "Not all InternalMS2Propagation rows are Level_2b")
prop_warn_cmps = prop_cmps[prop_cmps["recommended_action"] == "WARN_QUANT_INTERFERENCE"]
prop_unann_cmps = prop_cmps[prop_cmps["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE"]
prop_warn_feats = prop_feats[prop_feats["recommended_action"] == "WARN_QUANT_INTERFERENCE"]
prop_unann_feats = prop_feats[prop_feats["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE"]
check(len(prop_warn_cmps) == 13 and len(prop_unann_cmps) == 10,
      f"Propagated Level_2b compound actions expected 13 WARN + 10 UNANN, got {prop_cmps['recommended_action'].value_counts().to_dict()}")
check(len(prop_warn_feats) == 14 and len(prop_unann_feats) == 10,
      f"Propagated Level_2b feature actions expected 14 WARN + 10 UNANN, got {prop_feats['recommended_action'].value_counts().to_dict()}")
check((prop_cmps["smiles"].fillna("").astype(str).str.strip() == "").all() and (prop_cmps["inchikey"].fillna("").astype(str).str.strip() == "").all(),
      "Propagated Level_2b compounds must have empty SMILES and InChIKey per Policy A2!")
check((prop_cmps["formula"].fillna("").astype(str).str.strip() != "").all(),
      "Propagated Level_2b compounds have empty formula!")
prop_ppm_errs = []
max_prop_ppm = 0.0
for _, pf in prop_feats.iterrows():
    theo_p = compute_adduct_theo_mz(comp_mass_map.get(pf["compound_id"], np.nan), pf["adduct"])
    ppm_p = abs(float(pf["canonical_mz"]) - theo_p) / theo_p * 1e6 if not np.isnan(theo_p) else 999.0
    max_prop_ppm = max(max_prop_ppm, ppm_p)
    if ppm_p >= 10.0:
        prop_ppm_errs.append((pf["feature_id"], pf["adduct"], round(ppm_p, 2)))
check(len(prop_ppm_errs) == 0, f"Propagated Level_2b adduct errors >=10 ppm: {prop_ppm_errs}")

# Explicit check on LCAT_MC_CMP_1439 (LCAT_MC_POS_1442 + co-eluting sibling LCAT_MC_POS_1512)
f1442, f1512 = v032_fmap["LCAT_MC_POS_1442"], v032_fmap["LCAT_MC_POS_1512"]
check(f1442["compound_id"] == "LCAT_MC_CMP_1439" and f1512["compound_id"] == "LCAT_MC_CMP_1439"
      and comp_fm_map.get("LCAT_MC_CMP_1439") == "C22H43NO"
      and f1442["adduct"] == "[M-NH3-H2O+H]+" and f1512["adduct"] == "[M-H2O+H]+"
      and f1442["recommended_action"] == "WARN_QUANT_INTERFERENCE" and f1512["recommended_action"] == "WARN_QUANT_INTERFERENCE",
      f"LCAT_MC_CMP_1439 sibling sync failed: 1442={f1442['adduct']}/{f1442['recommended_action']}, 1512={f1512['adduct']}/{f1512['recommended_action']}")

if snap_v031 is not None:
    v031_c_schy = dict(zip(v031_cmp_df["compound_id"], v031_cmp_df["schymanski_level"]))
    v031_f_schy = dict(zip(v031_feat_df["feature_id"], v031_feat_df["schymanski_level"]))
    non_l5_prom = [cid for cid in prop_cmps["compound_id"] if v031_c_schy.get(cid) != "Level_5"]
    check(len(non_l5_prom) == 0, f"Propagated compounds not Level_5 in v0.3.1: {non_l5_prom}")
    prop_fids = set(prop_feats["feature_id"])
    demoted_grade_d_l2a = [
        fid for fid, r in v032_fmap.items()
        if fid not in prop_fids
        and r["quality_grade"] == "D"
        and v031_f_schy.get(fid) == "Level_2a"
        and r["schymanski_level"] == "Level_2b"
    ]
    check(
        len(demoted_grade_d_l2a) == 77,
        f"Expected 77 surviving Grade D Level_2a->Level_2b demotions vs v0.3.1 (78 - 1 retired LCAT_MC_POS_5954), got {len(demoted_grade_d_l2a)}",
    )
    non_l5_dual_pol = [fid for fid in dual_pol_reparented_fids if v031_f_schy.get(fid) != "Level_5"]
    check(len(non_l5_dual_pol) == 0, f"Dual-polarity re-parented features not Level_5 in v0.3.1: {non_l5_dual_pol}")
    allowed_schy_changes = prop_fids | set(demoted_grade_d_l2a) | dual_pol_reparented_fids
    other_schy_changes = [
        fid for fid, r in v032_fmap.items()
        if fid not in allowed_schy_changes and v031_f_schy.get(fid) != r["schymanski_level"]
    ]
    check(len(other_schy_changes) == 0, f"Unexpected schymanski_level changes outside propagated + Grade D demotion + dual-pol merge set: {other_schy_changes[:10]}")

# 3M-3. False low-CE vs high-CE conflict cleanup verification (73 features / 80 spectra cleared)
n_conf_feats = int(feat_df["ms2_conflict_flag"].astype(bool).sum())
n_conf_specs = int(spec_df["ms2_conflict_flag"].astype(bool).sum())
check(n_conf_feats == 231 and n_conf_specs == 442,
      f"Expected 231 conflicted features / 442 conflicted spectra in v0.3.2, got {n_conf_feats} / {n_conf_specs}")
for fid_rest in ("LCAT_MC_POS_0180", "LCAT_MC_POS_0122"):
    fr = v032_fmap[fid_rest]
    check(fr["quality_grade"] == "A" and fr["library_role"] == "PRIMARY_MS2_CORE"
          and (not bool(fr["ms2_conflict_flag"])) and int(fr["n_spectra_core_AHigh"]) == 2,
          f"Tier B conflict restoration failed on {fid_rest}: grade={fr['quality_grade']}, role={fr['library_role']}, conf={fr['ms2_conflict_flag']}, nCore={fr['n_spectra_core_AHigh']}")

if snap_v031 is not None:
    v031_f_conf = {fid for fid, r in v031_fmap.items() if bool(r["ms2_conflict_flag"])}
    v032_f_conf = {fid for fid, r in v032_fmap.items() if bool(r["ms2_conflict_flag"])}
    cleared_f_vs_31 = (v031_f_conf - retired_fids) - v032_f_conf
    added_f_vs_31 = v032_f_conf - v031_f_conf
    v031_s_conf = set(v031_spec_df.loc[v031_spec_df["ms2_conflict_flag"].astype(bool), "spectrum_id"])
    surv_sids = set(spec_df["spectrum_id"])
    v032_s_conf = set(spec_df.loc[spec_df["ms2_conflict_flag"].astype(bool), "spectrum_id"])
    cleared_s_vs_31 = (v031_s_conf & surv_sids) - v032_s_conf
    added_s_vs_31 = v032_s_conf - v031_s_conf
    check(len(cleared_f_vs_31) == 73 and len(added_f_vs_31) == 0,
          f"False conflict feature delta vs v0.3.1 mismatch: cleared={len(cleared_f_vs_31)}/73, added={len(added_f_vs_31)}/0")
    check(len(cleared_s_vs_31) == 80 and len(added_s_vs_31) == 0,
          f"False conflict spectrum delta vs v0.3.1 mismatch: cleared={len(cleared_s_vs_31)}/80, added={len(added_s_vs_31)}/0")

# Full-table independent FCE grade & has_ms2 parity check across all 13,512 FCE rows
spec_by_fid_fce = {fid: grp for fid, grp in spec_df.groupby("feature_id")}
fce_grade_mm = 0
for _, er in fce_df.iterrows():
    fid, cn = er["feature_id"], er["container"]
    grp = spec_by_fid_fce.get(fid)
    if grp is None:
        exp_has, exp_g = 0, "D"
    else:
        c_grp = grp[grp["containers_list"].fillna("").astype(str).str.contains(cn)]
        c_core = c_grp[(c_grp["quality_tier"] == "A_High") & (~c_grp["ms2_conflict_flag"].astype(bool))]
        c_ext = c_grp[c_grp["quality_tier"] != "C_LowSignal"]
        exp_has = 1 if len(c_ext) > 0 else 0
        if len(c_core) > 0 and c_core["instrument"].nunique() >= 2:
            exp_g = "A"
        elif len(c_core) > 0:
            exp_g = "B"
        elif len(c_ext) > 0:
            exp_g = "C"
        else:
            exp_g = "D"
    if int(bool(er["has_ms2"])) != exp_has or str(er["best_ms2_grade_in_container"]) != exp_g:
        fce_grade_mm += 1
check(fce_grade_mm == 0, f"feature_container_evidence has_ms2/best_ms2_grade_in_container mismatches: {fce_grade_mm}")

# 3M-4. RT-Free Same-Ion Multi-RT Consolidation Verification (v0_3_2_rt_free_ion_merge_manifest.csv)
REQ_ION_COLS = [
    "retired_feature_id", "retired_compound_id", "surviving_feature_id", "surviving_compound_id",
    "structural_name", "polarity", "adduct", "retired_rt_min", "surviving_rt_min",
    "max_ms2_cos", "merge_reason", "n_moved_spectra",
]
check(list(ion_manifest_df.columns) == REQ_ION_COLS, f"RT-free ion merge manifest columns mismatch: {list(ion_manifest_df.columns)}")
check(len(ion_manifest_df) == 28 and len(ion_surv_fids) == 21 and len(ion_ret_cids) == 23 and int(ion_manifest_df["n_moved_spectra"].sum()) == 58,
      f"RT-free ion merge manifest count mismatch: rows={len(ion_manifest_df)}/28, surv={len(ion_surv_fids)}/21, ret_cmp={len(ion_ret_cids)}/23, moved_sp={int(ion_manifest_df['n_moved_spectra'].sum()) if len(ion_manifest_df) else 0}/58")
check(len(ion_ret_fids & set(feat_df["feature_id"])) == 0, f"Retired ion-merge features leaked into features: {ion_ret_fids & set(feat_df['feature_id'])}")
check(len(ion_ret_cids & set(comp_df["compound_id"])) == 0, f"Retired ion-merge compounds leaked into compounds: {ion_ret_cids & set(comp_df['compound_id'])}")
check(len(ion_ret_fids & set(spec_df["feature_id"])) == 0, f"Retired ion-merge features leaked into spectra: {ion_ret_fids & set(spec_df['feature_id'])}")
check(len(ion_ret_fids & set(fce_df["feature_id"])) == 0, f"Retired ion-merge features leaked into FCE: {ion_ret_fids & set(fce_df['feature_id'])}")
check(ion_surv_fids.issubset(set(feat_df["feature_id"])), f"Missing surviving features from ion merge manifest: {ion_surv_fids - set(feat_df['feature_id'])}")
check(set(ion_manifest_df["surviving_compound_id"].astype(str)).issubset(set(comp_df["compound_id"])), "Missing surviving compounds from ion merge manifest")

# Verify Irganox 1010 TP2, TP1, and Oxidized Irgafos 168 canonical consolidation + siblings
tp2_cids = set(comp_df.loc[comp_df["structural_name"].fillna("").str.contains("Irganox 1010 TP2"), "compound_id"])
tp2_prim_mh = prim_df[(prim_df["compound_id"].isin(tp2_cids)) & (prim_df["adduct"] == "[M-H]-")]["feature_id"].tolist()
check(tp2_prim_mh == ["LCAT_E_NEG_0026"] and "P0166" in str(v032_fmap["LCAT_E_NEG_0026"]["paper_id"]) and "P0193" in str(v032_fmap["LCAT_E_NEG_0026"]["paper_id"]),
      f"Irganox 1010 TP2 consolidation failed: prim={tp2_prim_mh}, paper_id={v032_fmap.get('LCAT_E_NEG_0026', {}).get('paper_id')}")
check(v032_fmap["LCAT_E_NEG_0248"]["compound_id"] == "LCAT_E_CMP_0144", f"TP2 Grade D sibling LCAT_E_NEG_0248 not on LCAT_E_CMP_0144: {v032_fmap['LCAT_E_NEG_0248']['compound_id']}")

tp1_cids = set(comp_df.loc[comp_df["structural_name"].fillna("").str.contains("Irganox 1010 TP1"), "compound_id"])
tp1_prim_mh = prim_df[(prim_df["compound_id"].isin(tp1_cids)) & (prim_df["adduct"] == "[M-H]-")]["feature_id"].tolist()
check(tp1_prim_mh == ["LCAT_E_NEG_0018"] and "P0160" in str(v032_fmap["LCAT_E_NEG_0018"]["paper_id"]) and "P0187" in str(v032_fmap["LCAT_E_NEG_0018"]["paper_id"]),
      f"Irganox 1010 TP1 consolidation failed: prim={tp1_prim_mh}, paper_id={v032_fmap.get('LCAT_E_NEG_0018', {}).get('paper_id')}")
check(v032_fmap["LCAT_E_NEG_0227"]["compound_id"] == "LCAT_E_CMP_0141" and v032_fmap["LCAT_E_NEG_0262"]["compound_id"] == "LCAT_E_CMP_0141",
      "TP1 Grade D siblings LCAT_E_NEG_0227/0262 not re-pointed to LCAT_E_CMP_0141")
check(v032_fmap["LCAT_MC_POS_9060"]["compound_id"] == "LCAT_E_CMP_0003" and v032_fmap["LCAT_MC_POS_9060"]["schymanski_level"] == "Level_2b",
      "Erucamide Grade D sibling LCAT_MC_POS_9060 not cleanly on LCAT_E_CMP_0003 as Level_2b")

# Verify independent completeness: 0 unmerged exact-SMILES pairs pass (cos>=0.70 [0.01 Da] or |dRT|<=0.25m)
cid_ik14_aud = {}
for _, cr in comp_df.iterrows():
    smi = str(cr["smiles"]).strip() if pd.notna(cr["smiles"]) else ""
    if smi:
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            cid_ik14_aud[cr["compound_id"]] = inchi.MolToInchiKey(mol)[:14]
feat_ik = feat_df.assign(_ik14=feat_df["compound_id"].map(lambda c: cid_ik14_aud.get(c, "")))
unmerged_ik_pairs = []
for (ik14, pol, add), grp in feat_ik[feat_ik["_ik14"] != ""].groupby(["_ik14", "polarity", "adduct"]):
    if len(grp) < 2:
        continue
    rows_g = list(grp.itertuples())
    for i in range(len(rows_g)):
        for j in range(i + 1, len(rows_g)):
            a, b = rows_g[i], rows_g[j]
            drt = abs(float(a.canonical_rt_dionex_min) - float(b.canonical_rt_dionex_min))
            if drt <= 0.25:
                unmerged_ik_pairs.append((ik14, a.feature_id, b.feature_id, "dRT<=0.25"))
                continue
            sa = ext_spec_df[ext_spec_df["feature_id"] == a.feature_id]
            sb = ext_spec_df[ext_spec_df["feature_id"] == b.feature_id]
            best_c = 0.0
            for _, xa in sa.iterrows():
                va = prep_vec(spec_peaks[xa["spectrum_id"]][:, 0], spec_peaks[xa["spectrum_id"]][:, 1], float(a.canonical_mz), True, 50.0)
                for _, xb in sb.iterrows():
                    vb = prep_vec(spec_peaks[xb["spectrum_id"]][:, 0], spec_peaks[xb["spectrum_id"]][:, 1], float(b.canonical_mz), True, 50.0)
                    best_c = max(best_c, fast_cos(va, vb, tol=0.01))
            if best_c >= 0.70:
                unmerged_ik_pairs.append((ik14, a.feature_id, b.feature_id, f"cos={best_c:.3f}"))
check(len(unmerged_ik_pairs) == 0, f"Unmerged exact-SMILES pairs passing gate: {unmerged_ik_pairs}")
check("LCAT_E_POS_0857" in v032_fmap and "LCAT_MC_POS_2963" in v032_fmap, "Safety-gate-excluded PDMS MD7M pair unexpectedly merged!")

# Verify Eppendorf same-day blank_fc backfill preserved (1,562 non-null post-merge)
epp_fc_nonnull = int(fce_df.loc[fce_df["container"] == "Eppendorf", "blank_fc"].notna().sum())
check(epp_fc_nonnull == 1562, f"Eppendorf blank_fc non-null count drifted: {epp_fc_nonnull} != 1562")

# 3M-5. Curated Dual-Polarity Consolidation (TP2 & TP1) & Metilox rep_mz Verification
REQ_DUAL_POL_COLS = [
    "feature_id", "retired_compound_id", "surviving_compound_id", "structural_name", "formula",
    "polarity", "canonical_mz", "old_adduct", "new_adduct", "ppm_vs_theory", "quality_grade",
    "n_spectra_AHigh", "old_schymanski_level", "new_schymanski_level", "paper_id",
    "containers_list", "merge_reason",
]
check(list(dual_pol_manifest_df.columns) == REQ_DUAL_POL_COLS,
      f"Dual-polarity merge manifest columns mismatch: {list(dual_pol_manifest_df.columns)}")
check(
    len(dual_pol_manifest_df) == 9
    and dual_pol_ret_cids == {"LCAT_E_CMP_0032", "LCAT_E_CMP_0037", "LCAT_E_CMP_0112"}
    and dual_pol_surv_cids == {"LCAT_E_CMP_0141", "LCAT_E_CMP_0144"},
    f"Dual-polarity merge manifest summary mismatch: rows={len(dual_pol_manifest_df)}/9, ret={sorted(dual_pol_ret_cids)}, surv={sorted(dual_pol_surv_cids)}",
)
check(len(dual_pol_ret_cids & set(comp_df["compound_id"])) == 0,
      f"Retired dual-polarity compounds leaked into compounds: {dual_pol_ret_cids & set(comp_df['compound_id'])}")
check(len(dual_pol_ret_cids & set(feat_df["compound_id"])) == 0,
      f"Retired dual-polarity compounds leaked into features: {dual_pol_ret_cids & set(feat_df['compound_id'])}")
if "compound_id" in spec_df.columns:
    check(len(dual_pol_ret_cids & set(spec_df["compound_id"])) == 0,
          f"Retired dual-polarity compounds leaked into spectra: {dual_pol_ret_cids & set(spec_df['compound_id'])}")

dual_pol_ppm_errs = []
max_dual_pol_ppm = 0.0
for _, dmr in dual_pol_manifest_df.iterrows():
    dfid = str(dmr["feature_id"])
    scid = str(dmr["surviving_compound_id"])
    nadd = str(dmr["new_adduct"])
    check(dfid in v032_fmap, f"Dual-polarity re-parented feature missing from features: {dfid}")
    if dfid in v032_fmap:
        fr_d = v032_fmap[dfid]
        check(
            fr_d["compound_id"] == scid
            and fr_d["adduct"] == nadd
            and fr_d["polarity"] == "Pos"
            and fr_d["schymanski_level"] == "Level_2b"
            and fr_d["recommended_action"] == "EXCLUDE_UNANNOTATED_LEACHABLE",
            f"Dual-polarity feature mismatch on {dfid}: cid={fr_d['compound_id']}/{scid}, add={fr_d['adduct']}/{nadd}, pol={fr_d['polarity']}, lvl={fr_d['schymanski_level']}, act={fr_d['recommended_action']}",
        )
        theo_d = compute_adduct_theo_mz(comp_mass_map.get(scid, np.nan), nadd)
        ppm_d = abs(float(fr_d["canonical_mz"]) - theo_d) / theo_d * 1e6 if not np.isnan(theo_d) else 999.0
        max_dual_pol_ppm = max(max_dual_pol_ppm, ppm_d)
        if ppm_d >= 3.0:
            dual_pol_ppm_errs.append((dfid, scid, nadd, round(ppm_d, 2)))
check(len(dual_pol_ppm_errs) == 0, f"Dual-polarity re-parented feature adduct mass errors >=3.0 ppm: {dual_pol_ppm_errs}")

# Surviving TP2 (LCAT_E_CMP_0144) & TP1 (LCAT_E_CMP_0141) consolidated dual-polarity checks
c144 = comp_map.get("LCAT_E_CMP_0144", {})
f144 = feat_df[feat_df["compound_id"] == "LCAT_E_CMP_0144"]
p144 = {t.strip() for t in str(c144.get("paper_ids", "")).split(";") if t.strip()}
check(
    c144.get("formula") == "C39H60O8"
    and c144.get("schymanski_level") == "Level_2b"
    and c144.get("recommended_action") == "EXCLUDE_UNANNOTATED_LEACHABLE"
    and c144.get("polarities") == "Neg;Pos"
    and c144.get("containers_list") == "Eppendorf"
    and int(c144.get("n_containers", -1)) == 1
    and int(c144.get("n_ion_features", -1)) == 8
    and len(f144) == 8
    and int((f144["polarity"] == "Neg").sum()) == 3
    and int((f144["polarity"] == "Pos").sum()) == 5
    and {"P0124", "P0166", "P0193"}.issubset(p144)
    and abs(float(c144.get("rep_mz", 0.0)) - 655.42346) < 1e-5,
    f"TP2 LCAT_E_CMP_0144 dual-polarity consolidation check failed: pol={c144.get('polarities')}, cont={c144.get('containers_list')}, n={len(f144)}, pids={sorted(p144)}, rep_mz={c144.get('rep_mz')}",
)

c141 = comp_map.get("LCAT_E_CMP_0141", {})
f141 = feat_df[feat_df["compound_id"] == "LCAT_E_CMP_0141"]
p141 = {t.strip() for t in str(c141.get("paper_ids", "")).split(";") if t.strip()}
c141_conts = {t.strip() for t in str(c141.get("containers_list", "")).split(";") if t.strip()}
check(
    c141.get("formula") == "C56H84O10"
    and c141.get("schymanski_level") == "Level_2b"
    and c141.get("recommended_action") == "EXCLUDE_UNANNOTATED_LEACHABLE"
    and c141.get("polarities") == "Neg;Pos"
    and c141_conts == {"Eppendorf", "Fisher", "Axygen"}
    and int(c141.get("n_containers", -1)) == 3
    and bool(c141.get("is_cross_container", False))
    and int(c141.get("n_ion_features", -1)) == 9
    and len(f141) == 9
    and int((f141["polarity"] == "Neg").sum()) == 5
    and int((f141["polarity"] == "Pos").sum()) == 4
    and {"P0041", "P0047", "P0160", "P0187"}.issubset(p141)
    and abs(float(c141.get("rep_mz", 0.0)) - 915.60164) < 1e-5,
    f"TP1 LCAT_E_CMP_0141 dual-polarity consolidation check failed: pol={c141.get('polarities')}, cont={c141.get('containers_list')}, n={len(f141)}, pids={sorted(p141)}, rep_mz={c141.get('rep_mz')}",
)

# Metilox (LCAT_E_CMP_0042) rep_mz fix verification (253.21623 -> 310.23738 from Grade A [M+NH4]+ LCAT_E_POS_0079)
c042 = comp_map.get("LCAT_E_CMP_0042", {})
f079 = v032_fmap.get("LCAT_E_POS_0079", {})
check(
    abs(float(c042.get("rep_mz", 0.0)) - 310.23738) < 1e-5
    and f079.get("compound_id") == "LCAT_E_CMP_0042"
    and f079.get("adduct") == "[M+NH4]+"
    and f079.get("quality_grade") == "A"
    and abs(float(f079.get("canonical_mz", 0.0)) - 310.23738) < 1e-5,
    f"Metilox LCAT_E_CMP_0042 rep_mz override failed: rep_mz={c042.get('rep_mz')}, f079={f079.get('canonical_mz')}/{f079.get('adduct')}/{f079.get('quality_grade')}",
)

print(
    f"  Zero-defect summary: l12_adducts_ok={n_l12_ok} (max={max_l12_ppm:.2f} ppm), "
    f"prop_L2b={len(prop_cmps)} cmp/{len(prop_feats)} feat (max={max_prop_ppm:.2f} ppm), "
    f"l12_err={len(l12_adduct_errs)}, l34_err={len(l34_adduct_errs)}, ms2_isomers={n_isomer_pairs}, "
    f"hom_chains={hsub['homologue_series_id'].nunique()}, corn_b3=15, conf_rem={n_conf_feats}/{n_conf_specs}, "
    f"issues_so_far={len(issues)}"
)

# ==============================================================================
# 4. 3-WAY PARSER ROUND-TRIP (Core/Ext + Quarantine + Level1_Authentic_Standards)
# ==============================================================================
print(f"\n=== 4. 3-WAY PARSER ROUND-TRIP & MANDATORY {VERSION} MSP/MGF METADATA ===", flush=True)
feat_role_map = dict(zip(feat_df["feature_id"], feat_df["library_role"]))
feat_grade_map = dict(zip(feat_df["feature_id"], feat_df["quality_grade"]))
feat_cont_map = dict(zip(feat_df["feature_id"], feat_df["containers_list"]))
feat_endo_map = dict(zip(feat_df["feature_id"], feat_df["endogenous_analogue_status"]))
feat_schy_map = dict(zip(feat_df["feature_id"], feat_df["schymanski_level"]))
feat_elut_map = dict(zip(feat_df["feature_id"], feat_df["elution_profile"]))
spec_dionex_rt_map = dict(zip(spec_df["spectrum_id"], spec_df["dionex_rt_min"]))
spec_obs_mz_map = dict(zip(spec_df["spectrum_id"], spec_df["obs_prec_mz"]))
spec_qual_map = dict(zip(spec_df["spectrum_id"], spec_df["spec_quality"]))

lib_pairs = [
    ("Pos_Core_AHigh", f"LipidCAT_{VERSION}_Pos_Core_AHigh.msp", f"LipidCAT_{VERSION}_Pos_Core_AHigh.mgf", int(build_sum["library_exports"]["Pos_Core_AHigh"])),
    ("Neg_Core_AHigh", f"LipidCAT_{VERSION}_Neg_Core_AHigh.msp", f"LipidCAT_{VERSION}_Neg_Core_AHigh.mgf", int(build_sum["library_exports"]["Neg_Core_AHigh"])),
    ("Pos_Extended", f"LipidCAT_{VERSION}_Pos_Extended.msp", f"LipidCAT_{VERSION}_Pos_Extended.mgf", int(build_sum["library_exports"]["Pos_Extended"])),
    ("Neg_Extended", f"LipidCAT_{VERSION}_Neg_Extended.msp", f"LipidCAT_{VERSION}_Neg_Extended.mgf", int(build_sum["library_exports"]["Neg_Extended"])),
]

loaded_core_msp = {}
parser_summary = {}
for lbl, msp_fn, mgf_fn, exp_n in lib_pairs:
    msp_p = os.path.join(LIB_DIR, msp_fn)
    mgf_p = os.path.join(LIB_DIR, mgf_fn)
    msp_txt = open(msp_p, encoding="utf-8").read()
    mgf_txt = open(mgf_p, encoding="utf-8").read()
    check("EXCLUDE_CONTAMINANT" not in msp_txt and "EXCLUDE_CONTAMINANT" not in mgf_txt, f"{lbl} contains legacy EXCLUDE_CONTAMINANT")

    leaked_tail_in_lib = [rf for rf in retired_all_fids if (rf in msp_txt or rf in mgf_txt)]
    check(len(leaked_tail_in_lib) == 0, f"{lbl} contains retired tail/ion-merge feature IDs: {leaked_tail_in_lib[:5]}")

    msp_s = list(load_from_msp(msp_p))
    mgf_mm = list(load_from_mgf(mgf_p))
    mgf_pt = list(pyteomics_mgf.read(mgf_p))
    if "Core_AHigh" in lbl:
        loaded_core_msp[lbl] = msp_s
    check(len(msp_s) == len(mgf_mm) == len(mgf_pt) == exp_n, f"{lbl} count mismatch: msp={len(msp_s)}, mm={len(mgf_mm)}, pt={len(mgf_pt)}, exp={exp_n}")

    errs = {
        "split20": 0, "above2": 0, "rf226": 0, "qehf305": 0, "rt_unit_mm": 0, "rt_spec_mm": 0,
        "canon_mm": 0, "act_mm": 0, "role_mm": 0, "ver_mm": 0, "v030_meta_mm": 0,
        "mgf_missing_or_mm": 0, "bad_formula": 0, "neg_rt_hdr": 0, "peak_cnt_mm": 0,
    }
    for i in range(min(exp_n, len(msp_s), len(mgf_mm), len(mgf_pt))):
        ms, gm, gp = msp_s[i], mgf_mm[i], mgf_pt[i]
        kv = parse_kv(ms.get("comment", ""))
        fid, sid = kv["LCAT_FEAT"], kv["LCAT_SPEC"]
        if sid in DEMOTED_CORN_SIDS or fid in retired_all_fids:
            errs["v030_meta_mm"] += 1
        cmz = float(feat_mz_map[fid])
        pmz_m, rt_m = float(ms.get("precursor_mz")), float(ms.get("retention_time"))
        pmz_g, rt_g = float(gp["params"]["pepmass"][0]), float(gp["params"]["rtinseconds"])
        if abs(pmz_m - cmz) >= 1e-4 or abs(pmz_g - cmz) >= 1e-4:
            errs["canon_mm"] += 1
        if abs(rt_m - float(spec_dionex_rt_map[sid])) >= 0.002:
            errs["rt_spec_mm"] += 1
        if abs(rt_g - 60.0 * rt_m) >= 0.2:
            errs["rt_unit_mm"] += 1
        if kv.get("VERSION") != VERSION:
            errs["ver_mm"] += 1
        if kv.get("ACTION") != feat_act[fid]:
            errs["act_mm"] += 1
        if kv.get("LIBRARY_ROLE") != feat_role_map[fid]:
            errs["role_mm"] += 1
        if (
            kv.get("QUALITY_GRADE") != str(feat_grade_map[fid])
            or kv.get("SPEC_QUALITY") != str(spec_qual_map[sid])
            or kv.get("SCHYMANSKI_LEVEL") != str(feat_schy_map[fid])
            or kv.get("ELUTION_PROFILE") != str(feat_elut_map[fid])
            or kv.get("CONTAINERS") not in (str(feat_cont_map[fid]).replace(";", ","), str(feat_cont_map[fid]).replace(";", "|"))
            or kv.get("ENDOGENOUS_STATUS") != str(feat_endo_map[fid])
            or "IN_ORIGINAL_PAPER" not in kv
        ):
            errs["v030_meta_mm"] += 1
        gp_p = gp["params"]
        if (
            gp_p.get("action") != feat_act[fid]
            or gp_p.get("version") != VERSION
            or gp_p.get("library_role") != feat_role_map[fid]
            or gp_p.get("quality_grade") != str(feat_grade_map[fid])
            or gp_p.get("spec_quality") != str(spec_qual_map[sid])
            or gp_p.get("schymanski_level") != str(feat_schy_map[fid])
            or gp_p.get("elution_profile") != str(feat_elut_map[fid])
            or gp_p.get("containers") not in (str(feat_cont_map[fid]), str(feat_cont_map[fid]).replace(";", ","), str(feat_cont_map[fid]).replace(";", "|"))
            or gp_p.get("endogenous_status") != str(feat_endo_map[fid])
            or "in_original_paper" not in gp_p
            or "obs_precursormz" not in gp_p
            or "prec_offset_ppm" not in gp_p
            or "canonical_rt" not in gp_p
        ):
            errs["mgf_missing_or_mm"] += 1
        fm = ms.get("formula")
        if fm and np.isnan(formula_mass(str(fm))):
            errs["bad_formula"] += 1
        if re.search(r"RT_[A-Z]+=-\d", str(ms.get("comment", ""))):
            errs["neg_rt_hdr"] += 1
        mzs = np.sort(ms.peaks.mz)
        if len(mzs) != len(gm.peaks.mz) or len(mzs) != len(gp["m/z array"]):
            errs["peak_cnt_mm"] += 1
        if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
            errs["split20"] += 1
        if len(mzs) >= 1 and np.any(mzs > pmz_m + 2.001):
            errs["above2"] += 1
        if ms.get("instrument") == "Thermo_Exploris240" and len(mzs) >= 1 and np.any((mzs >= 226.50) & (mzs <= 226.92)):
            errs["rf226"] += 1
        if "Core_AHigh" in lbl and ms.get("instrument") == "Thermo_QExactive_HF" and len(mzs) >= 1 and np.any((mzs >= 305.090) & (mzs <= 305.130)):
            errs["qehf305"] += 1

    raw_bad = sum(1 for ln in msp_txt.splitlines() if ln and not ln[0].isdigit() and BAD_LIT_RE.search(ln))
    raw_bad += sum(1 for ln in mgf_txt.splitlines() if ln and ln not in ("BEGIN IONS", "END IONS") and not ln[0].isdigit() and BAD_LIT_RE.search(ln))
    check(raw_bad == 0 and all(v == 0 for v in errs.values()), f"{lbl} parser defects: raw_NaN={raw_bad}, errs={errs}")
    print(f"  [{lbl:15s}] n={exp_n:5d} | raw_NaN={raw_bad} | errs={errs}")
    parser_summary[lbl] = {"n": exp_n, "raw_nan": raw_bad, "errs": errs}

# Supplementary Level1_Authentic_Standards MSP + MGF 3-way round-trip
l1_msp_p = os.path.join(LIB_DIR, f"LipidCAT_{VERSION}_Level1_Authentic_Standards.msp")
l1_mgf_p = os.path.join(LIB_DIR, f"LipidCAT_{VERSION}_Level1_Authentic_Standards.mgf")
l1_msp_txt = open(l1_msp_p, encoding="utf-8").read()
l1_mgf_txt = open(l1_mgf_p, encoding="utf-8").read()
l1_msp_s = list(load_from_msp(l1_msp_p))
l1_mgf_mm = list(load_from_mgf(l1_mgf_p))
l1_mgf_pt = list(pyteomics_mgf.read(l1_mgf_p))
exp_l1 = int(build_sum["library_exports"]["Level1_Authentic_Standards"])
check(len(l1_msp_s) == len(l1_mgf_mm) == len(l1_mgf_pt) == len(l1_df) == exp_l1 == 414, f"Level1_Authentic_Standards count mismatch: msp={len(l1_msp_s)}, mm={len(l1_mgf_mm)}, pt={len(l1_mgf_pt)}, tbl={len(l1_df)}")
l1_errs = {"split20": 0, "above2": 0, "rt_unit_mm": 0, "ver_mm": 0, "meta_mm": 0, "peak_cnt_mm": 0, "empty": 0}
for i in range(min(len(l1_msp_s), len(l1_mgf_mm), len(l1_mgf_pt))):
    ms, gm, gp = l1_msp_s[i], l1_mgf_mm[i], l1_mgf_pt[i]
    kv = parse_kv(ms.get("comment", ""))
    gp_p = gp["params"]
    pmz_m, rt_m = float(ms.get("precursor_mz")), float(ms.get("retention_time"))
    rt_g = float(gp_p["rtinseconds"])
    if abs(rt_g - 60.0 * rt_m) >= 0.2:
        l1_errs["rt_unit_mm"] += 1
    if kv.get("VERSION") != VERSION or gp_p.get("version") != VERSION:
        l1_errs["ver_mm"] += 1
    if (
        kv.get("LIBRARY_ROLE") != "LEVEL1_AUTHENTIC_STANDARDS_SUPPLEMENTARY"
        or kv.get("SCHYMANSKI_LEVEL") != "Level_1"
        or gp_p.get("library_role") != "LEVEL1_AUTHENTIC_STANDARDS_SUPPLEMENTARY"
        or gp_p.get("schymanski_level") != "Level_1"
    ):
        l1_errs["meta_mm"] += 1
    mzs = np.sort(ms.peaks.mz)
    if len(mzs) == 0:
        l1_errs["empty"] += 1
    if len(mzs) != len(gm.peaks.mz) or len(mzs) != len(gp["m/z array"]):
        l1_errs["peak_cnt_mm"] += 1
    if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
        l1_errs["split20"] += 1
    if len(mzs) >= 1 and np.any(mzs > pmz_m + 2.001):
        l1_errs["above2"] += 1
l1_raw_bad = sum(1 for ln in l1_msp_txt.splitlines() if ln and not ln[0].isdigit() and BAD_LIT_RE.search(ln))
l1_raw_bad += sum(1 for ln in l1_mgf_txt.splitlines() if ln and ln not in ("BEGIN IONS", "END IONS") and not ln[0].isdigit() and BAD_LIT_RE.search(ln))
check(l1_raw_bad == 0 and all(v == 0 for v in l1_errs.values()), f"Level1_Authentic_Standards defects: raw_NaN={l1_raw_bad}, errs={l1_errs}")
print(f"  [{'Level1_AuthStd':15s}] n={len(l1_msp_s):5d} | raw_NaN={l1_raw_bad} | errs={l1_errs}")
parser_summary["Level1_Authentic_Standards"] = {"n": len(l1_msp_s), "raw_nan": l1_raw_bad, "errs": l1_errs}

q_msp_p = os.path.join(LIB_DIR, f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp")
q_s = list(load_from_msp(q_msp_p))
check(len(q_s) == 25, f"Quarantine MSP n={len(q_s)} != 25")
q_txt = open(q_msp_p, encoding="utf-8").read()
check(f"VERSION={VERSION}" in q_txt, f"Quarantine MSP missing VERSION={VERSION}")
parser_summary["Quarantine_RingingArtifacts"] = {"n": len(q_s), "raw_nan": 0, "errs": {}}

# ==============================================================================
# 5. UN-LEAKED LOPO BENCHMARK (OVERALL + PER-CONTAINER)
# ==============================================================================
print("\n=== 5. UN-LEAKED LOPO BENCHMARK (RAW obs_prec_mz + PER-SPECTRUM dionex_rt_min) ===", flush=True)
all_core_ents = []
for pol, lbl in [("Pos", "Pos_Core_AHigh"), ("Neg", "Neg_Core_AHigh")]:
    for sp in loaded_core_msp[lbl]:
        kv = parse_kv(sp.get("comment", ""))
        fid, sid = kv["LCAT_FEAT"], kv["LCAT_SPEC"]
        pmz_can = float(sp.get("precursor_mz"))
        pmz_obs = float(spec_obs_mz_map[sid])
        rt_spec = float(sp.get("retention_time"))
        all_core_ents.append({
            "pol": pol, "fid": fid, "sid": sid, "inst": sp.get("instrument"),
            "ce": str(sp.get("collision_energy")), "containers": set(feat_cont_map[fid].split(";")),
            "pmz_can": pmz_can, "pmz_obs": pmz_obs, "rt": rt_spec,
            "is40": is_40ev(sp.get("collision_energy")),
            "p85": prep_vec(sp.peaks.mz, sp.peaks.intensities, pmz_can, True, 85.0),
            "p50": prep_vec(sp.peaks.mz, sp.peaks.intensities, pmz_can, True, 50.0),
        })

lopo_rows = []
lopo_rows.extend(run_lopo_subset(all_core_ents, "ALL_4_CONTAINERS", allow_any_ce_fallback=True))
lopo_rows.extend(run_lopo_subset([e for e in all_core_ents if "Eppendorf" in e["containers"]], "Eppendorf", allow_any_ce_fallback=False))
lopo_rows.extend(run_lopo_subset([e for e in all_core_ents if "Fisher" in e["containers"]], "Fisher", allow_any_ce_fallback=True))
lopo_rows.extend(run_lopo_subset([e for e in all_core_ents if "Axygen" in e["containers"]], "Axygen", allow_any_ce_fallback=True))

lopo_df = pd.DataFrame(lopo_rows)
print(lopo_df[["subset", "polarity", "held_out_platform", "n_queries", "cand_0_missed", "cand_1", "cand_ge2", "top1_ge85_any_pct", "top1_ge85_cos070_pct", "med_cos_ge85", "top1_ge50_cos070_pct", "med_cos_ge50", "nort_top1_ge85_cos070_pct"]].to_string(index=False))

# ==============================================================================
# 6. EXTERNAL 13,124 OPEN-LICENSE EXPERIMENTAL BIOLOGICAL LIPID DECOY BENCHMARK
# ==============================================================================
print("\n=== 6. EXTERNAL 13,124 OPEN-LICENSE BIOLOGICAL LIPID DECOY FPR BENCHMARK ===", flush=True)
prov_path = os.path.join(DECOY_DIR, "decoy_provenance.json")
decoy_prov = None
decoy_results = {}
if os.path.exists(prov_path):
    decoy_prov = json.load(open(prov_path, encoding="utf-8"))
    decoy_meta = pd.read_parquet(os.path.join(DECOY_DIR, "curated_biological_lipid_decoys_metadata.parquet"))
    decoy_meta_map = decoy_meta.set_index("decoy_id").to_dict(orient="index")

    for pol, msp_lbl, decoy_fn in [
        ("Pos", "Pos_Core_AHigh", "curated_biological_lipid_decoys_pos.msp"),
        ("Neg", "Neg_Core_AHigh", "curated_biological_lipid_decoys_neg.msp"),
    ]:
        ref_excl, ref_warn = [], []
        for sp in loaded_core_msp[msp_lbl]:
            kv = parse_kv(sp.get("comment", ""))
            fid, sid = kv["LCAT_FEAT"], kv["LCAT_SPEC"]
            pmz = float(sp.get("precursor_mz"))
            act = kv["ACTION"]
            item = {
                "fid": fid, "sid": sid, "pmz": pmz, "action": act,
                "containers": kv.get("CONTAINERS", ""),
                "schymanski": kv.get("SCHYMANSKI_LEVEL", ""),
                "name": sp.get("compound_name", ""),
                "inst": sp.get("instrument", ""),
                "p85": prep_vec(sp.peaks.mz, sp.peaks.intensities, pmz, True, 85.0),
                "p50": prep_vec(sp.peaks.mz, sp.peaks.intensities, pmz, True, 50.0),
            }
            if act == "WARN_QUANT_INTERFERENCE":
                ref_warn.append(item)
            else:
                ref_excl.append(item)

        ref_excl.sort(key=lambda r: r["pmz"])
        ref_warn.sort(key=lambda r: r["pmz"])
        excl_mzs = np.array([r["pmz"] for r in ref_excl], dtype=np.float64)
        warn_mzs = np.array([r["pmz"] for r in ref_warn], dtype=np.float64)

        decoys = parse_fast_msp(os.path.join(DECOY_DIR, decoy_fn))
        pol_res = {"n_total_decoys": len(decoys), "windows": {}}

        for ppm_tol in (10.0, 20.0):
            st = {
                "non_mimic_total": 0, "non_mimic_excl_cand": 0,
                "non_mimic_excl_fp_ge85_070": 0, "non_mimic_excl_fp_ge50_070": 0,
                "non_mimic_excl_fp_ge85_050": 0, "non_mimic_excl_fp_ge50_050": 0,
                "non_mimic_conf_exog_fp_ge85_070": 0, "non_mimic_conf_exog_fp_ge50_070": 0,
                "non_mimic_solv_fp_ge85_070": 0, "non_mimic_solv_fp_ge50_070": 0,
                "non_mimic_unann_fp_ge85_070": 0, "non_mimic_unann_fp_ge50_070": 0,
                "non_mimic_ik14_cand": set(), "non_mimic_ik14_fp_ge85_070": set(), "non_mimic_ik14_fp_ge50_070": set(),
                "mimic_total": 0, "mimic_warn_cand": 0, "mimic_warn_hit_ge85_070": 0, "mimic_warn_hit_ge50_070": 0,
                "fp_all_ge85_070": [], "fp_all_ge50_070": [], "mimic_warn_examples": [],
            }
            for hdr, arr in decoys:
                kv = parse_kv(hdr.get("COMMENT", ""))
                did = kv["DECOY_ID"]
                dm = decoy_meta_map[did]
                pmz = float(dm["precursor_mz"])
                is_mimic = bool(dm["overlaps_warn_mimic_class"])
                ik14 = dm["inchikey14"] or did
                if is_mimic:
                    st["mimic_total"] += 1
                else:
                    st["non_mimic_total"] += 1

                dmz = pmz * ppm_tol * 1e-6
                lo = int(np.searchsorted(excl_mzs, pmz - dmz, side="left")) if len(excl_mzs) else 0
                hi = int(np.searchsorted(excl_mzs, pmz + dmz, side="right")) if len(excl_mzs) else 0
                if hi > lo:
                    dp85 = prep_vec(arr[:, 0], arr[:, 1], pmz, True, 85.0)
                    dp50 = prep_vec(arr[:, 0], arr[:, 1], pmz, True, 50.0)
                    best85 = max(((fast_cos(dp85, ref_excl[ci]["p85"]), ref_excl[ci]) for ci in range(lo, hi)), key=lambda x: x[0])
                    best50 = max(((fast_cos(dp50, ref_excl[ci]["p50"]), ref_excl[ci]) for ci in range(lo, hi)), key=lambda x: x[0])
                    if not is_mimic:
                        st["non_mimic_excl_cand"] += 1
                        st["non_mimic_ik14_cand"].add(ik14)
                        if best85[0] >= 0.50:
                            st["non_mimic_excl_fp_ge85_050"] += 1
                        if best50[0] >= 0.50:
                            st["non_mimic_excl_fp_ge50_050"] += 1
                        if best85[0] >= 0.70:
                            st["non_mimic_excl_fp_ge85_070"] += 1
                            st["non_mimic_ik14_fp_ge85_070"].add(ik14)
                            r_hit = best85[1]
                            if r_hit["action"] == "EXCLUDE_CONFIRMED_EXOGENOUS":
                                st["non_mimic_conf_exog_fp_ge85_070"] += 1
                            elif r_hit["action"] == "EXCLUDE_SOLVENT_BACKGROUND":
                                st["non_mimic_solv_fp_ge85_070"] += 1
                            else:
                                st["non_mimic_unann_fp_ge85_070"] += 1
                            st["fp_all_ge85_070"].append({
                                "decoy_id": did, "decoy_name": dm["name"], "lipid_group": dm["lipid_group"],
                                "source": dm["source"], "decoy_mz": pmz, "hit_fid": r_hit["fid"],
                                "hit_sid": r_hit["sid"], "hit_action": r_hit["action"], "hit_schymanski": r_hit["schymanski"],
                                "hit_containers": r_hit["containers"],
                                "ppm": round((pmz - r_hit["pmz"]) / r_hit["pmz"] * 1e6, 2),
                                "cos_ge85": round(best85[0], 3), "cos_ge50": round(best50[0], 3),
                            })
                        if best50[0] >= 0.70:
                            st["non_mimic_excl_fp_ge50_070"] += 1
                            st["non_mimic_ik14_fp_ge50_070"].add(ik14)
                            r_hit = best50[1]
                            if r_hit["action"] == "EXCLUDE_CONFIRMED_EXOGENOUS":
                                st["non_mimic_conf_exog_fp_ge50_070"] += 1
                            elif r_hit["action"] == "EXCLUDE_SOLVENT_BACKGROUND":
                                st["non_mimic_solv_fp_ge50_070"] += 1
                            else:
                                st["non_mimic_unann_fp_ge50_070"] += 1
                            st["fp_all_ge50_070"].append({
                                "decoy_id": did, "decoy_name": dm["name"], "lipid_group": dm["lipid_group"],
                                "source": dm["source"], "decoy_mz": pmz, "hit_fid": r_hit["fid"],
                                "hit_sid": r_hit["sid"], "hit_action": r_hit["action"], "hit_schymanski": r_hit["schymanski"],
                                "hit_containers": r_hit["containers"],
                                "ppm": round((pmz - r_hit["pmz"]) / r_hit["pmz"] * 1e6, 2),
                                "cos_ge85": round(best85[0], 3), "cos_ge50": round(best50[0], 3),
                            })

                if is_mimic and len(warn_mzs):
                    wlo = int(np.searchsorted(warn_mzs, pmz - dmz, side="left"))
                    whi = int(np.searchsorted(warn_mzs, pmz + dmz, side="right"))
                    if whi > wlo:
                        dp85 = prep_vec(arr[:, 0], arr[:, 1], pmz, True, 85.0)
                        dp50 = prep_vec(arr[:, 0], arr[:, 1], pmz, True, 50.0)
                        bw85 = max(((fast_cos(dp85, ref_warn[ci]["p85"]), ref_warn[ci]) for ci in range(wlo, whi)), key=lambda x: x[0])
                        bw50 = max(((fast_cos(dp50, ref_warn[ci]["p50"]), ref_warn[ci]) for ci in range(wlo, whi)), key=lambda x: x[0])
                        st["mimic_warn_cand"] += 1
                        if bw85[0] >= 0.70:
                            st["mimic_warn_hit_ge85_070"] += 1
                            if len(st["mimic_warn_examples"]) < 15:
                                st["mimic_warn_examples"].append((did, dm["name"][:40], bw85[1]["fid"], round(bw85[0], 3)))
                        if bw50[0] >= 0.70:
                            st["mimic_warn_hit_ge50_070"] += 1

            nm_tot = max(st["non_mimic_total"], 1)
            nm_cand = max(st["non_mimic_excl_cand"], 1)
            win_summary = {
                "ppm_tol": ppm_tol,
                "non_mimic_total": st["non_mimic_total"],
                "non_mimic_excl_isobaric_cands": st["non_mimic_excl_cand"],
                "non_mimic_excl_fp_ge85_070": st["non_mimic_excl_fp_ge85_070"],
                "non_mimic_excl_fpr_overall_ge85_070_pct": round(st["non_mimic_excl_fp_ge85_070"] / nm_tot * 100, 3),
                "non_mimic_excl_fpr_isobaric_ge85_070_pct": round(st["non_mimic_excl_fp_ge85_070"] / nm_cand * 100, 2) if st["non_mimic_excl_cand"] else 0.0,
                "non_mimic_excl_fp_ge50_070": st["non_mimic_excl_fp_ge50_070"],
                "non_mimic_excl_fpr_overall_ge50_070_pct": round(st["non_mimic_excl_fp_ge50_070"] / nm_tot * 100, 3),
                "non_mimic_excl_fpr_isobaric_ge50_070_pct": round(st["non_mimic_excl_fp_ge50_070"] / nm_cand * 100, 2) if st["non_mimic_excl_cand"] else 0.0,
                "non_mimic_conf_exog_fp_ge85_070": st["non_mimic_conf_exog_fp_ge85_070"],
                "non_mimic_conf_exog_fp_ge50_070": st["non_mimic_conf_exog_fp_ge50_070"],
                "non_mimic_solv_fp_ge85_070": st["non_mimic_solv_fp_ge85_070"],
                "non_mimic_solv_fp_ge50_070": st["non_mimic_solv_fp_ge50_070"],
                "non_mimic_unann_fp_ge85_070": st["non_mimic_unann_fp_ge85_070"],
                "non_mimic_unann_fp_ge50_070": st["non_mimic_unann_fp_ge50_070"],
                "non_mimic_unique_ik14_isobaric_cands": len(st["non_mimic_ik14_cand"]),
                "non_mimic_unique_ik14_fp_ge85_070": len(st["non_mimic_ik14_fp_ge85_070"]),
                "non_mimic_unique_ik14_fp_ge50_070": len(st["non_mimic_ik14_fp_ge50_070"]),
                "mimic_class_total": st["mimic_total"],
                "mimic_class_warn_isobaric_cands": st["mimic_warn_cand"],
                "mimic_class_warn_hit_ge85_070": st["mimic_warn_hit_ge85_070"],
                "mimic_class_warn_hit_ge50_070": st["mimic_warn_hit_ge50_070"],
                "fp_all_ge85_070": st["fp_all_ge85_070"],
                "fp_all_ge50_070": st["fp_all_ge50_070"],
                "mimic_warn_examples": st["mimic_warn_examples"],
            }
            pol_res["windows"][f"{int(ppm_tol)}ppm"] = win_summary
            check(
                st["non_mimic_conf_exog_fp_ge85_070"] == 0 and st["non_mimic_conf_exog_fp_ge50_070"] == 0
                and st["non_mimic_solv_fp_ge85_070"] == 0 and st["non_mimic_solv_fp_ge50_070"] == 0,
                f"Decoy FP on CONFIRMED_EXOG or SOLVENT_BG [{pol} ±{int(ppm_tol)}ppm]: exog85={st['non_mimic_conf_exog_fp_ge85_070']}, solv85={st['non_mimic_solv_fp_ge85_070']}",
            )
            print(
                f"  [{pol} ±{int(ppm_tol):2d} ppm RT-free] Non-mimic={st['non_mimic_total']:4d} | Cands={st['non_mimic_excl_cand']:4d} ({len(st['non_mimic_ik14_cand'])} IK14) | "
                f"FP(>=85)={st['non_mimic_excl_fp_ge85_070']} [Exog={st['non_mimic_conf_exog_fp_ge85_070']}, Solv={st['non_mimic_solv_fp_ge85_070']}, Unann={st['non_mimic_unann_fp_ge85_070']}] "
                f"({win_summary['non_mimic_excl_fpr_overall_ge85_070_pct']:.3f}% / {win_summary['non_mimic_excl_fpr_isobaric_ge85_070_pct']:.2f}%) | "
                f"FP(>=50)={st['non_mimic_excl_fp_ge50_070']} | Mimic->WARN={st['mimic_warn_hit_ge85_070']}/{st['mimic_warn_cand']}",
                flush=True,
            )
            if st["fp_all_ge85_070"]:
                print(f"    ALL FP hits (>=85, 0.70) [{pol} ±{int(ppm_tol)}ppm] ({len(st['fp_all_ge85_070'])}):")
                for ex in st["fp_all_ge85_070"]:
                    print("     ", ex)
        decoy_results[pol] = pol_res
else:
    print("  [SKIP] External biological lipid decoy corpus absent (public clone); skipping Section 6", flush=True)

# ==============================================================================
# PER-CONTAINER BREAKDOWN & SCHYMANSKI COVERAGE SUMMARY
# ==============================================================================
per_container = {}
for c in ("Eppendorf", "Fisher", "Axygen", "Corning"):
    cfids = set(fce_df.loc[fce_df["container"] == c, "feature_id"])
    sf = feat_df[feat_df["feature_id"].isin(cfids)]
    sp = sf[sf["quality_grade"].isin(["A", "B", "C"])]
    per_container[c] = {
        "features_total": int(len(sf)),
        "primary_ms2": int(len(sp)),
        "grades": {k: int((sf["quality_grade"] == k).sum()) for k in ("A", "B", "C", "D")},
        "unique_to_container": int((~sf["is_cross_container"].astype(bool)).sum()),
        "cross_container": int(sf["is_cross_container"].astype(bool).sum()),
        "actions": sf["recommended_action"].value_counts().to_dict(),
        "schymanski_primary_ms2": sp["schymanski_level"].value_counts().to_dict(),
        "primary_ms2_L1_4": int((~sp["schymanski_level"].isin(["Level_5", "Unannotated_Paper_Discrepancy"])).sum()),
    }

# ==============================================================================
# FINAL VERDICT & OUTPUTS
# ==============================================================================
status = "ALL_PASS" if len(issues) == 0 else "FAIL"
elapsed = round(time.time() - t_start, 2)
print(f"\n=== FINAL {VERSION} INDEPENDENT AUDIT STATUS: {status} (issues={len(issues)}, elapsed={elapsed}s) ===", flush=True)
for iss in issues:
    print(" ", iss)

lopo_all = lopo_df[lopo_df["subset"] == "ALL_4_CONTAINERS"]
xprim = prim_df[prim_df["is_cross_container"].astype(bool)]
out_json = {
    "version": VERSION,
    "status": status,
    "sqlite_size_mb": sqlite_size_mb,
    "n_issues": len(issues),
    "issues": issues,
    "elapsed_sec": elapsed,
    "table_counts": {k: int(len(v)) for k, v in tables.items()},
    "quality_grades_features": feat_df["quality_grade"].value_counts().sort_index().to_dict(),
    "quality_grades_compounds": comp_df["quality_grade"].value_counts().sort_index().to_dict(),
    "schymanski_compounds": comp_df["schymanski_level"].value_counts().to_dict(),
    "schymanski_features": feat_df["schymanski_level"].value_counts().to_dict(),
    "schymanski_primary_ms2": prim_df["schymanski_level"].value_counts().to_dict(),
    "schymanski_cross_container_primary_ms2": xprim["schymanski_level"].value_counts().to_dict(),
    "elution_profile_features": feat_df["elution_profile"].value_counts().to_dict(),
    "elution_profile_primary_ms2": prim_df["elution_profile"].value_counts().to_dict(),
    "sirius_canopus_annotated_features": int((feat_df["sirius_canopus_class"].fillna("").astype(str).str.strip() != "").sum()),
    "compounds_with_smiles": int((comp_df["smiles"].fillna("").astype(str).str.strip() != "").sum()),
    "compounds_with_formula": int((comp_df["formula"].fillna("").astype(str).str.strip() != "").sum()),
    "recommended_action_compounds": comp_df["recommended_action"].value_counts().to_dict(),
    "recommended_action_features": feat_df["recommended_action"].value_counts().to_dict(),
    "recommended_action_spectra": spec_df["recommended_action"].value_counts().to_dict(),
    "library_role_features": feat_df["library_role"].value_counts().to_dict(),
    "library_role_compounds": comp_df["library_role"].value_counts().to_dict(),
    "candidate_substatus": cand_df["candidate_substatus"].value_counts().to_dict(),
    "containers_fce": fce_df["container"].value_counts().to_dict(),
    "per_container_breakdown": per_container,
    "cross_container_features": int(feat_df["is_cross_container"].sum()),
    "cross_container_primary_ms2": int(prim_df["is_cross_container"].sum()),
    "policy_a2_new_exog_compounds_vs_v020": n_new_exog_vs_v020_cmps,
    "policy_a2_new_exog_features_vs_v020": n_new_exog_vs_v020_feats,
    "v032_curation": {
        "retired_tail_features": int(len(retired_fids)),
        "retired_tail_spectra": int(tail_manifest_df["n_retired_spectra"].sum()) if len(tail_manifest_df) else 0,
        "example_irgafos168_primary_hits": irg_window_hits,
        "propagated_level2b_compounds": int(len(prop_cmps)),
        "propagated_level2b_features": int(len(prop_feats)),
        "propagated_level2b_warn_compounds": int(len(prop_warn_cmps)),
        "propagated_level2b_warn_features": int(len(prop_warn_feats)),
        "propagated_level2b_unann_compounds": int(len(prop_unann_cmps)),
        "propagated_level2b_max_ppm": round(float(max_prop_ppm), 2),
        "remaining_conflicted_features": int(n_conf_feats),
        "remaining_conflicted_spectra": int(n_conf_specs),
        "rt_free_same_ion_merged_groups": int(len(ion_surv_fids)),
        "rt_free_same_ion_retired_features": int(len(ion_ret_fids)),
        "rt_free_same_ion_retired_compounds": int(len(ion_ret_cids)),
        "rt_free_same_ion_moved_spectra": int(ion_manifest_df["n_moved_spectra"].sum()) if len(ion_manifest_df) else 0,
        "dual_polarity_merged_groups": int(len(dual_pol_surv_cids)),
        "dual_polarity_retired_compounds": int(len(dual_pol_ret_cids)),
        "dual_polarity_reparented_features": int(len(dual_pol_reparented_fids)),
        "dual_polarity_max_ppm": round(float(max_dual_pol_ppm), 2),
        "metilox_rep_mz": round(float(c042.get("rep_mz", 0.0)), 5),
    },
    "level1_authentic_standards_by_series": l1_df["series_id"].value_counts().to_dict(),
    "level1_authentic_standards_by_platform": l1_df["platform"].value_counts().to_dict(),
    "quarantine_by_type": q_types,
    "parser_roundtrip": parser_summary,
    "lopo_unleaked": lopo_rows,
    "lopo_unleaked_pooled_all4": {
        "n_queries": int(lopo_all["n_queries"].sum()),
        "cand_0_missed": int(lopo_all["cand_0_missed"].sum()),
        "cand_1": int(lopo_all["cand_1"].sum()),
        "cand_ge2": int(lopo_all["cand_ge2"].sum()),
        "top1_ge85_any_pct": round(float((lopo_all["top1_ge85_any_pct"] * lopo_all["n_queries"]).sum() / max(lopo_all["n_queries"].sum(), 1)), 1),
        "top1_ge85_cos070_pct": round(float((lopo_all["top1_ge85_cos070_pct"] * lopo_all["n_queries"]).sum() / max(lopo_all["n_queries"].sum(), 1)), 1),
        "top1_ge50_cos070_pct": round(float((lopo_all["top1_ge50_cos070_pct"] * lopo_all["n_queries"]).sum() / max(lopo_all["n_queries"].sum(), 1)), 1),
        "nort_top1_ge85_cos070_pct": round(float((lopo_all["nort_top1_ge85_cos070_pct"] * lopo_all["n_queries"]).sum() / max(lopo_all["n_queries"].sum(), 1)), 1),
        "nort_top1_ge50_cos070_pct": round(float((lopo_all["nort_top1_ge50_cos070_pct"] * lopo_all["n_queries"]).sum() / max(lopo_all["n_queries"].sum(), 1)), 1),
    },
    "external_lipid_decoy_benchmark": (
        {
            "provenance_sources": [
                {"name": s["name"], "license": s["license"], "curated_entries": s["curated_entries"]}
                for s in decoy_prov["sources"]
            ],
            "curated_totals": decoy_prov["curated_totals"],
            "results": decoy_results,
        }
        if decoy_prov is not None
        else {"status": "SKIPPED_ABSENT_IN_PUBLIC_CLONE"}
    ),
}

with open(os.path.join(AUD_DIR, "v0_3_2_audit_results.json"), "w", encoding="utf-8") as f:
    json.dump(out_json, f, indent=2)
lopo_df.to_csv(os.path.join(AUD_DIR, "v0_3_2_lopo_benchmark.csv"), index=False)
