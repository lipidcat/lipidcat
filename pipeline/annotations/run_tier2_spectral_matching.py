"""
Lipid CAT v0.3.0 — Tier 2 Experimental Spectral Library Matching (Level 2a & Analog Level 3)
=============================================================================================
Matches all unannotated primary_ms2_features in ref_db/lipid_cat_v0.2.0.sqlite against
read-only experimental HRMS/MS libraries (MassBank 2026.11, clean GNPS2 sub-libraries,
optional targeted MoNA experimental sub-libraries, and explicitly-tagged GNPS_NIST14_READONLY
for lookup ONLY — NEVER redistributed into ref_db/).

Outputs (gitignored):
  processed_data/exploration/05_v030_annotation/tier2_level2a/
    - tier2_level2a_candidates.parquet
    - tier2_level2a_candidates.csv
    - tier2_summary.json
"""

import os
import re
import json
import math
import time
import sqlite3
import warnings
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
import ms_entropy
from rdkit import Chem
from rdkit.Chem import inchi as rd_inchi

warnings.filterwarnings("ignore")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
SQLITE_PATH = os.path.join(REPO_ROOT, "ref_db", "lipid_cat_v0.2.0.sqlite")

BASE_V030 = os.path.join(REPO_ROOT, "processed_data", "exploration", "05_v030_annotation")
LIB_DIR = os.path.join(BASE_V030, "libraries")
LIB_PROV_PATH = os.path.join(LIB_DIR, "libraries_provenance.json")
SUSPECT_DIR = os.path.join(BASE_V030, "suspects")
DECOY_META_PATH = os.path.join(
    REPO_ROOT, "processed_data", "exploration", "03_pilot_feasibility", "decoy_benchmark",
    "curated_biological_lipid_decoys_metadata.parquet",
)
OUT_DIR = os.path.join(BASE_V030, "tier2_level2a")
os.makedirs(OUT_DIR, exist_ok=True)

# Biological trap regex: flags endogenous lipids, steroids, hormones, bile acids, sphingolipids,
# glycerolipids, phospholipids, and known endogenous fatty-acyl mimics for mandatory chemist review.
BIO_TRAP_RE = re.compile(
    r"\b(?:estradiol|estriol|estrone|androsterone|testosterone|dihydrotestosterone|progesterone|"
    r"pregnenolone|cortisol|cortisone|corticosterone|aldosterone|cholesterol|cholestanol|sitosterol|"
    r"campesterol|ergosterol|stigmasterol|lanosterol|desmosterol|dehydroepiandrosterone|dhea|"
    r"cholic acid|deoxycholic|chenodeoxycholic|lithocholic|ursodeoxycholic|taurocholic|glycocholic|"
    r"bile acid|sphingosine|sphinganine|phytosphingosine|ceramide|sphingomyelin|glucosylceramide|"
    r"galactosylceramide|lactosylceramide|phosphatidylcholine|phosphatidylethanolamine|"
    r"phosphatidylinositol|phosphatidylglycerol|phosphatidylserine|phosphatidic acid|cardiolipin|"
    r"lysophosphatidyl|triacylglycerol|tripalmitin|tristearin|triolein|trilinolein|trilaurin|trimyristin|"
    r"diacylglycerol|dipalmitin|distearin|diolein|monoacylglycerol|monopalmitin|monostearin|monoolein|"
    r"acylcarnitine|palmitoylcarnitine|oleoylcarnitine|stearoylcarnitine|carnitine|"
    r"palmitamide|palmitic amide|oleamide|stearamide|erucamide|behenamide|myristamide|lauramide|"
    r"oleic acid|stearic acid|palmitic acid|linoleic acid|linolenic acid|arachidonic acid|arachidic acid|"
    r"myristic acid|behenic acid|docosahexaenoic|eicosapentaenoic|prostaglandin|leukotriene|"
    r"thromboxane|tocopherol|retinol|retinoic acid|cholecalciferol|ergocalciferol|vitamin d|"
    r"coenzyme q|ubiquinone|anandamide|2-arachidonoylglycerol|androstan|pregnan|estran|cholestan|"
    r"17-alpha-|17-beta-|3-alpha-hydroxy-5-beta-androstan)\b|"
    r"\b(?:PC|LPC|PE|LPE|PI|LPI|PG|LPG|PS|LPS|PA|LPA|CL|SM|Cer|HexCer|LacCer|TG|TAG|DG|DAG|MG|MAG|CE|CAR)\s*\(\d",
    re.I,
)

BIO_ONTOLOGY_RE = re.compile(
    r"steroid|sterol|bile acid|sphingolipid|ceramide|phosphosphingolipid|glycerophospho|"
    r"glycerolipid|triradyl|diradyl|monoradyl|fatty acid|fatty amide|eicosanoid|prenol|retinoid|"
    r"vitamin d|acylcarnitine|estrane|androstane|pregnane|cholestane|hydroxysteroid|oxosteroid",
    re.I,
)

GC_EI_RE = re.compile(r"\b(?:GC-EI|EI-B|GC-MS|CI-B|EI-Q|GC-TOF|GC-QTOF|GC-Orbitrap)\b", re.I)
LOW_RES_RE = re.compile(r"\b(?:QQ|QQQ|IT|LIT|QIT|LC-ESI-Q|LC-ESI-IT)\b", re.I)

COMMENT_KV_RE = re.compile(r"([A-Za-z0-9_#-]+)=([^;\"\n]+)")
IK_RE = re.compile(r"\b([A-Z]{14}-[A-Z]{10}-[A-Z])\b")


def clean_str(v):
    if v is None:
        return ""
    if isinstance(v, float) and np.isnan(v):
        return ""
    s = str(v).strip()
    if s.lower() in ("nan", "none", "null", "n/a", "na"):
        return ""
    return s


def prep_spectrum(peaks, prec_mz, max_peaks=60):
    """Return sorted numpy arrays (mzs, ints_norm) after precursor removal & >=50 Da filtering."""
    if not peaks:
        return None
    arr = np.asarray(peaks, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] < 2:
        return None
    mzs = arr[:, 0]
    ints = arr[:, 1]
    mask = np.isfinite(mzs) & np.isfinite(ints) & (mzs >= 50.0) & (ints > 0)
    # Remove precursor isotope window [-0.5, +2.5 Da]
    mask &= ~((mzs >= prec_mz - 0.5) & (mzs <= prec_mz + 2.5))
    mzs = mzs[mask]
    ints = ints[mask]
    if len(mzs) < 1:
        return None
    mx = ints.max()
    if mx <= 0:
        return None
    rel = ints / mx
    keep = rel >= 0.005
    mzs = mzs[keep]
    rel = rel[keep]
    if len(mzs) > max_peaks:
        idx = np.argpartition(rel, -max_peaks)[-max_peaks:]
        mzs = mzs[idx]
        rel = rel[idx]
    order = np.argsort(mzs)
    mzs = mzs[order]
    rel = rel[order]

    # Precompute L2 normalized vectors for standard cosine (>=50 and >=85) and weighted cosine
    n50 = np.linalg.norm(rel)
    v50 = rel / n50 if n50 > 0 else rel

    w = np.sqrt(mzs) * np.sqrt(rel)
    nw = np.linalg.norm(w)
    vw = w / nw if nw > 0 else w

    m85 = mzs >= 85.0
    mzs85 = mzs[m85]
    rel85 = rel[m85]
    if len(mzs85) > 0:
        n85 = np.linalg.norm(rel85)
        v85 = rel85 / n85 if n85 > 0 else rel85
    else:
        v85 = np.empty(0, dtype=np.float64)

    # ms_entropy cleaned spectrum (m/z, intensity sum=1)
    ent_arr = np.column_stack([mzs, rel]).astype(np.float32)
    ent_arr = ms_entropy.clean_spectrum(ent_arr, min_ms2_difference_in_da=0.02, noise_threshold=0.005)
    return {
        "mzs": mzs,
        "rel": rel,
        "v50": v50,
        "vw": vw,
        "mzs85": mzs85,
        "v85": v85,
        "ent": ent_arr,
    }


def greedy_cosine(m1, v1, m2, v2, tol=0.02):
    """Exact greedy 1-to-1 cosine similarity between two L2-normalized sorted spectra."""
    if len(m1) == 0 or len(m2) == 0:
        return 0.0, 0
    # Two-pointer candidate pair generation (O(N+M) for sparse peaks)
    pairs = []
    j0 = 0
    n2 = len(m2)
    for i in range(len(m1)):
        mi = m1[i]
        while j0 < n2 and m2[j0] < mi - tol:
            j0 += 1
        j = j0
        while j < n2 and m2[j] <= mi + tol:
            pairs.append((v1[i] * v2[j], i, j))
            j += 1
    if not pairs:
        return 0.0, 0
    if len(pairs) == 1:
        return float(pairs[0][0]), 1
    pairs.sort(key=lambda x: x[0], reverse=True)
    used1 = set()
    used2 = set()
    dot = 0.0
    matched = 0
    for prod, i, j in pairs:
        if i not in used1 and j not in used2:
            used1.add(i)
            used2.add(j)
            dot += prod
            matched += 1
    return float(min(1.0, dot)), matched


def greedy_modified_cosine(m1, v1, prec1, m2, v2, prec2, tol=0.02):
    """Exact greedy 1-to-1 Modified Cosine (direct fragment OR neutral-loss shifted by prec1-prec2)."""
    if len(m1) == 0 or len(m2) == 0:
        return 0.0, 0
    dm = prec1 - prec2
    pairs = []
    n2 = len(m2)

    # Direct matches: m1[i] ~ m2[j]
    j0 = 0
    for i in range(len(m1)):
        mi = m1[i]
        while j0 < n2 and m2[j0] < mi - tol:
            j0 += 1
        j = j0
        while j < n2 and m2[j] <= mi + tol:
            pairs.append((v1[i] * v2[j], i, j))
            j += 1

    # Shifted matches: m1[i] - dm ~ m2[j]
    if abs(dm) > tol:
        j0 = 0
        for i in range(len(m1)):
            target = m1[i] - dm
            while j0 < n2 and m2[j0] < target - tol:
                j0 += 1
            j = j0
            while j < n2 and m2[j] <= target + tol:
                pairs.append((v1[i] * v2[j], i, j))
                j += 1

    if not pairs:
        return 0.0, 0
    pairs.sort(key=lambda x: x[0], reverse=True)
    used1 = set()
    used2 = set()
    dot = 0.0
    matched = 0
    for prod, i, j in pairs:
        if i not in used1 and j not in used2:
            used1.add(i)
            used2.add(j)
            dot += prod
            matched += 1
    return float(min(1.0, dot)), matched


def load_suspect_and_lipid_indexes():
    """Load CC-BY-4.0 NORMAN SLE suspect DBs + LIPID MAPS LMSD + local decoy metadata."""
    ik14_to_dbs = defaultdict(set)
    ik14_to_plastchem = set()

    sle_specs = [
        ("S119_PLASTCHEM", "S119_PLASTCHEM.csv", ["InChIKey"], True),
        ("S133_MPLEACH", "S133_MPLEACH.csv", ["InChIKey"], True),
        ("S77_FCCDB", "S77_FCCDB.csv", ["InChIKey"], False),
        ("S47_ECHAPLASTICS", "S47_ECHAPLASTICS.csv", ["INCHIKEY"], False),
        ("S48_CPPDB_A", "S48_CPPDB_A.csv", ["INCHIKEY"], False),
        ("S49_CPPDB_B", "S49_CPPDB_B.csv", ["INCHIKEY"], False),
        ("S0_SUSDAT", "S0_SUSDAT.csv", ["StdInChIKey", "MS_Ready_StdInChIKey"], False),
    ]
    for db_name, fn, cols, is_pm in sle_specs:
        fp = os.path.join(SUSPECT_DIR, fn)
        if not os.path.exists(fp):
            continue
        try:
            df = pd.read_csv(fp, usecols=lambda c: c in cols, low_memory=False, encoding="utf-8-sig")
        except Exception:
            df = pd.read_csv(fp, usecols=lambda c: c in cols, low_memory=False, encoding="latin1")
        n_ik = 0
        for col in cols:
            if col not in df.columns:
                continue
            for val in df[col].dropna().astype(str):
                s = val.strip()
                if len(s) >= 14:
                    ik14 = s[:14].upper()
                    if ik14.isalpha():
                        ik14_to_dbs[ik14].add(db_name)
                        if is_pm:
                            ik14_to_plastchem.add(ik14)
                        n_ik += 1
        print(f"  Indexed suspect DB {db_name:18s}: {n_ik:,} InChIKey14 entries", flush=True)

    # LIPID MAPS LMSD
    lmsd_ik14 = {}
    lmsd_path = os.path.join(SUSPECT_DIR, "lmsd_parsed.csv")
    if os.path.exists(lmsd_path):
        ldf = pd.read_csv(lmsd_path, low_memory=False)
        for r in lmsd_df_iter(ldf):
            ik14 = r["ik14"]
            if ik14 and ik14 not in lmsd_ik14:
                lmsd_ik14[ik14] = (r["cat"], r["main_class"], r["name"])
        print(f"  Indexed LIPID MAPS LMSD          : {len(lmsd_ik14):,} unique InChIKey14 lipids", flush=True)

    # Local curated biological lipid decoys metadata
    decoy_ik14 = {}
    if os.path.exists(DECOY_META_PATH):
        ddf = pd.read_parquet(DECOY_META_PATH)
        for r in ddf.itertuples(index=False):
            ik = clean_str(getattr(r, "inchikey14", ""))
            if len(ik) == 14 and ik not in decoy_ik14:
                decoy_ik14[ik.upper()] = clean_str(getattr(r, "lipid_group", "Biological_Lipid"))
        print(f"  Indexed local lipid decoys       : {len(decoy_ik14):,} unique InChIKey14 lipids", flush=True)

    return ik14_to_dbs, ik14_to_plastchem, lmsd_ik14, decoy_ik14


def lmsd_df_iter(ldf):
    for r in ldf.itertuples(index=False):
        ik = clean_str(getattr(r, "inchikey14", ""))
        if len(ik) == 14:
            yield {
                "ik14": ik.upper(),
                "cat": clean_str(getattr(r, "category", "")),
                "main_class": clean_str(getattr(r, "main_class", "")),
                "name": clean_str(getattr(r, "name", "")),
            }


def parse_msp_library(lib_entry):
    """Fast streaming parser for MassBank RIKEN, GNPS2, and MoNA MSP libraries."""
    fp = lib_entry["local_path"]
    source_db = lib_entry["source_db"]
    redist = lib_entry["redistribution_class"]
    lic = lib_entry["license"]

    records = []
    meta = {}
    peaks = []
    in_peaks = False

    def flush():
        nonlocal meta, peaks, in_peaks
        if not meta or len(peaks) < 3:
            meta, peaks, in_peaks = {}, [], False
            return
        # Check polarity
        ion_raw = (meta.get("IONMODE") or meta.get("ION_MODE") or "").strip().lower()
        adduct = clean_str(meta.get("PRECURSORTYPE") or meta.get("ADDUCT") or "")
        pol = None
        if ion_raw.startswith("p"):
            pol = "Pos"
        elif ion_raw.startswith("n"):
            pol = "Neg"
        elif adduct.endswith("+") or "]+" in adduct or "]2+" in adduct:
            pol = "Pos"
        elif adduct.endswith("-") or "]-" in adduct or "]2-" in adduct:
            pol = "Neg"
        if pol is None:
            meta, peaks, in_peaks = {}, [], False
            return

        # Skip GC-EI / in-silico / low-res records
        inst_type = clean_str(meta.get("INSTRUMENTTYPE") or meta.get("INSTRUMENT") or "")
        if GC_EI_RE.search(inst_type) or LOW_RES_RE.search(inst_type):
            meta, peaks, in_peaks = {}, [], False
            return
        name = clean_str(meta.get("NAME") or "")
        if "in-silico" in name.lower() or "lipidblast" in inst_type.lower():
            meta, peaks, in_peaks = {}, [], False
            return

        pmz_s = meta.get("PRECURSORMZ") or meta.get("PRECURSOR_MZ") or meta.get("EXACTMASS") or ""
        try:
            pmz = float(str(pmz_s).split()[0])
        except Exception:
            meta, peaks, in_peaks = {}, [], False
            return
        if not (50.0 <= pmz <= 2000.0):
            meta, peaks, in_peaks = {}, [], False
            return

        sp = prep_spectrum(peaks, pmz, max_peaks=60)
        if sp is None or len(sp["mzs"]) < 2:
            meta, peaks, in_peaks = {}, [], False
            return

        ik = clean_str(meta.get("INCHIKEY") or meta.get("INCHI_KEY") or "")
        smi = clean_str(meta.get("SMILES") or meta.get("ISOMERIC_SMILES") or "")
        comm = meta.get("COMMENT") or ""
        if comm:
            if not ik:
                m_ik = IK_RE.search(comm)
                if m_ik:
                    ik = m_ik.group(1)
            if not smi:
                for k, v in COMMENT_KV_RE.findall(comm):
                    kl = k.lower()
                    if kl in ("smiles", "computed_smiles", "isomeric_smiles") and not smi:
                        smi = v.strip()
        ik14 = ik[:14].upper() if len(ik) >= 14 else ""

        records.append({
            "source_db": source_db,
            "redistribution_class": redist,
            "license": lic,
            "pol": pol,
            "prec_mz": pmz,
            "name": name[:160],
            "adduct": adduct[:32],
            "formula": clean_str(meta.get("FORMULA") or "")[:40],
            "inchikey": ik[:32],
            "inchikey14": ik14,
            "smiles": smi[:300],
            "ontology": clean_str(meta.get("ONTOLOGY") or "")[:80],
            "instrument": inst_type[:60],
            "ce": clean_str(meta.get("COLLISIONENERGY") or "")[:40],
            "db_id": clean_str(meta.get("DB#") or meta.get("SPECTRUMID") or "")[:60],
            "sp": sp,
        })
        meta, peaks, in_peaks = {}, [], False

    with open(fp, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s:
                if in_peaks or meta:
                    flush()
                continue
            if not in_peaks:
                if ":" in s:
                    k, v = s.split(":", 1)
                    ku = k.strip().upper()
                    v = v.strip()
                    if ku == "NAME" and meta:
                        flush()
                    if ku == "NUM PEAKS":
                        in_peaks = True
                    elif ku == "COMMENT":
                        meta["COMMENT"] = (meta.get("COMMENT", "") + "; " + v).strip("; ")
                    elif ku not in meta or not meta[ku]:
                        meta[ku] = v
                else:
                    parts = s.split()
                    if len(parts) >= 2:
                        try:
                            peaks.append((float(parts[0]), float(parts[1])))
                            in_peaks = True
                        except Exception:
                            pass
            else:
                parts = s.split()
                if len(parts) >= 2:
                    try:
                        peaks.append((float(parts[0]), float(parts[1])))
                    except Exception:
                        if ":" in s:
                            flush()
                            k, v = s.split(":", 1)
                            meta[k.strip().upper()] = v.strip()
        flush()

    return records


def load_query_features():
    """Load all unannotated primary_ms2_features (6,434 strict + 2 metadata-drift rows = 6,436) and top-2 usable spectra."""
    con = sqlite3.connect(SQLITE_PATH)
    q_feats = pd.read_sql(
        """
        SELECT f.feature_id, f.compound_id, f.polarity, f.canonical_mz, f.canonical_rt_dionex_min,
               f.adduct, f.containers_list, f.is_cross_container, f.quality_grade, f.library_role,
               f.recommended_action, f.n_platforms_detected, c.annotation_level, c.structural_name
        FROM primary_ms2_features p
        JOIN features f ON p.feature_id = f.feature_id
        JOIN compounds c ON f.compound_id = c.compound_id
        WHERE c.annotation_level IN ('Unannotated', 'Unannotated_Paper_Discrepancy', 'Solvent_Overlap_SI1')
        """,
        con,
    )
    fids = tuple(q_feats["feature_id"].tolist())
    # Read usable spectra (non-C_LowSignal)
    spec_df = pd.read_sql(
        """
        SELECT spectrum_id, feature_id, instrument, acq_mode, collision_energy, quality_tier,
               precursor_purity, ms2_conflict_flag, is_primary_representative, obs_prec_mz,
               n_peaks, peaks_json
        FROM spectra
        WHERE quality_tier != 'C_LowSignal'
        """,
        con,
    )
    con.close()

    fid_set = set(fids)
    spec_df = spec_df[spec_df["feature_id"].isin(fid_set)].copy()

    tier_rank = {
        "A_High": 0, "B1_Chimeric": 1, "B2_LowFrag": 2,
        "B3_UnverifiedPurity_2023CSV": 3, "B4_OffRT": 4, "B5_SinglePlat_Gt1000Da": 5,
    }
    ce_rank = {
        "sHCD35-40-45": 0, "sHCD30-35-40-45-50": 0, "sHCD30-40-50": 0, "CID40": 0,
        "sHCD15-20-25": 1, "CID20": 1, "CID60": 2,
    }

    spec_by_fid = defaultdict(list)
    for r in spec_df.itertuples(index=False):
        try:
            pts = json.loads(r.peaks_json)
        except Exception:
            continue
        pur = float(r.precursor_purity) if pd.notna(r.precursor_purity) else None
        conf = 1 if (pd.notna(r.ms2_conflict_flag) and int(r.ms2_conflict_flag) != 0) else 0
        spec_by_fid[r.feature_id].append({
            "spectrum_id": r.spectrum_id,
            "instrument": r.instrument,
            "acq_mode": r.acq_mode,
            "ce": r.collision_energy,
            "tier": r.quality_tier,
            "purity": pur,
            "conflict": conf,
            "n_peaks": int(r.n_peaks),
            "pts": pts,
            "sort_key": (
                conf,
                tier_rank.get(r.quality_tier, 9),
                -(pur if pur is not None else -1.0),
                ce_rank.get(r.collision_energy, 5),
                -int(r.n_peaks),
            ),
        })

    queries = []
    for fr in q_feats.itertuples(index=False):
        slist = sorted(spec_by_fid.get(fr.feature_id, []), key=lambda x: x["sort_key"])
        if not slist:
            continue
        # Select top-1 best high-purity spectrum + up to 1 complementary spectrum (different CE or instrument)
        chosen = [slist[0]]
        for cand in slist[1:]:
            if cand["ce"] != slist[0]["ce"] or cand["instrument"] != slist[0]["instrument"]:
                if cand["tier"] == "A_High" or slist[0]["tier"] != "A_High":
                    chosen.append(cand)
                    break

        prepped = []
        for s in chosen:
            sp = prep_spectrum(s["pts"], float(fr.canonical_mz), max_peaks=60)
            if sp is not None and len(sp["mzs"]) >= 2:
                prepped.append((s, sp))
        if not prepped:
            continue

        is_prio = bool(int(fr.is_cross_container) == 1 or fr.quality_grade == "A")
        is_strict_unann = not (fr.annotation_level == "Unannotated" and clean_str(fr.structural_name) != "")
        queries.append({
            "feature_id": fr.feature_id,
            "compound_id": fr.compound_id,
            "pol": fr.polarity,
            "canonical_mz": float(fr.canonical_mz),
            "rt": float(fr.canonical_rt_dionex_min),
            "adduct": clean_str(fr.adduct),
            "containers": clean_str(fr.containers_list),
            "is_cross_container": int(fr.is_cross_container),
            "quality_grade": fr.quality_grade,
            "library_role": fr.library_role,
            "recommended_action": fr.recommended_action,
            "annotation_level": fr.annotation_level,
            "is_priority_1804": is_prio,
            "is_strict_unann_6434": is_strict_unann,
            "specs": prepped,
        })
    return queries, len(q_feats)


def eval_bio_trap(rec, lmsd_ik14, decoy_ik14):
    ik14 = rec["inchikey14"]
    reasons = []
    lmsd_cat = ""
    lmsd_mc = ""
    if ik14 and ik14 in lmsd_ik14:
        lmsd_cat, lmsd_mc, _ = lmsd_ik14[ik14]
        reasons.append(f"LMSD:{lmsd_cat}/{lmsd_mc}")
    if ik14 and ik14 in decoy_ik14:
        reasons.append(f"Decoy:{decoy_ik14[ik14]}")
    if BIO_TRAP_RE.search(rec["name"]):
        reasons.append("NameRegex:EndogenousLipidOrSteroid")
    if rec["ontology"] and BIO_ONTOLOGY_RE.search(rec["ontology"]):
        reasons.append(f"Ontology:{rec['ontology']}")
    return (len(reasons) > 0), "; ".join(reasons), lmsd_cat, lmsd_mc


def main():
    t0 = time.time()
    print("=== Lipid CAT v0.3.0 — Tier 2 Experimental Spectral Matching ===", flush=True)

    # 1. Load suspect & biological lipid trap indexes
    print("\n[1/5] Loading CC-BY-4.0 NORMAN SLE suspects + LIPID MAPS LMSD...", flush=True)
    ik14_to_dbs, ik14_to_plastchem, lmsd_ik14, decoy_ik14 = load_suspect_and_lipid_indexes()

    # 2. Load query features
    print("\n[2/5] Loading unannotated primary_ms2_features from ref_db/lipid_cat_v0.2.0.sqlite...", flush=True)
    queries, n_total_q = load_query_features()
    n_strict_q = sum(1 for q in queries if q["is_strict_unann_6434"])
    n_prio_q = sum(1 for q in queries if q["is_priority_1804"])
    print(f"  Loaded {len(queries):,}/{n_total_q:,} searchable features ({n_strict_q:,} strict unann; {n_prio_q:,} priority union)", flush=True)

    # 3. Load all reference MSP libraries
    print("\n[3/5] Streaming & indexing experimental reference MSP libraries...", flush=True)
    lib_prov = json.load(open(LIB_PROV_PATH, encoding="utf-8"))
    by_pol = {"Pos": [], "Neg": []}
    lib_parsed_counts = {}
    for le in lib_prov["libraries"]:
        t_l = time.time()
        recs = parse_msp_library(le)
        lib_parsed_counts[le["source_db"]] = len(recs)
        for r in recs:
            by_pol[r["pol"]].append(r)
        print(f"  Parsed {le['source_db']:28s}: {len(recs):7,} usable HRMS MS2 ({time.time()-t_l:.1f}s)", flush=True)

    # Sort each polarity by precursor m/z + build inverted fragment index for Modified Cosine analog search
    pol_mzs = {}
    pol_inv = {}
    for pol in ("Pos", "Neg"):
        by_pol[pol].sort(key=lambda r: r["prec_mz"])
        pol_mzs[pol] = np.array([r["prec_mz"] for r in by_pol[pol]], dtype=np.float64)
        inv = defaultdict(list)
        for idx, r in enumerate(by_pol[pol]):
            sp = r["sp"]
            mzs = sp["mzs"]
            rel = sp["rel"]
            # Top 6 peaks >= 60 Da for inverted analog prefilter
            m60 = np.where(mzs >= 60.0)[0]
            if len(m60) == 0:
                continue
            top_i = m60[np.argsort(rel[m60])[-6:]]
            seen_bins = set()
            for ti in top_i:
                b = int(round(mzs[ti] * 50.0))  # 0.02 Da bin
                if b not in seen_bins:
                    seen_bins.add(b)
                    inv[b].append(idx)
        # Drop ultra-common hydrocarbon/solvent bins (>6% of library) from analog shortlist index
        max_post = max(250, int(0.06 * len(by_pol[pol])))
        pol_inv[pol] = {b: arr for b, arr in inv.items() if len(arr) <= max_post}
        print(f"  Indexed {pol}: {len(by_pol[pol]):,} HRMS spectra | analog inv bins={len(pol_inv[pol]):,}", flush=True)

    # 4. Run Exact-Mass Level 2a Matching (+-10 ppm) + Modified-Cosine Analog Matching
    print("\n[4/5] Running exact-mass Level 2a (+-10 ppm) & Modified-Cosine analog matching...", flush=True)
    t_m = time.time()
    all_rows = []

    for qi, q in enumerate(queries):
        pol = q["pol"]
        libs = by_pol[pol]
        lmzs = pol_mzs[pol]
        inv = pol_inv[pol]
        qmz = q["canonical_mz"]

        # Exact-mass window +-10 ppm
        dm_tol = qmz * 10e-6
        lo = int(np.searchsorted(lmzs, qmz - dm_tol, side="left"))
        hi = int(np.searchsorted(lmzs, qmz + dm_tol, side="right"))

        exact_best = {}  # key -> hit dict
        if hi > lo:
            for s_meta, qsp in q["specs"]:
                for li in range(lo, hi):
                    rec = libs[li]
                    lsp = rec["sp"]
                    c50, n50 = greedy_cosine(qsp["mzs"], qsp["v50"], lsp["mzs"], lsp["v50"], tol=0.02)
                    c85, n85 = greedy_cosine(qsp["mzs85"], qsp["v85"], lsp["mzs85"], lsp["v85"], tol=0.02)
                    best_c = max(c50, c85)
                    if best_c < 0.65 or n50 < 3:
                        continue
                    cw, _ = greedy_cosine(qsp["mzs"], qsp["vw"], lsp["mzs"], lsp["vw"], tol=0.02)
                    try:
                        esim = float(
                            ms_entropy.calculate_entropy_similarity(
                                qsp["ent"], lsp["ent"], ms2_tolerance_in_da=0.02, clean_spectra=False
                            )
                        )
                    except Exception:
                        esim = 0.0
                    ppm = (qmz - rec["prec_mz"]) / rec["prec_mz"] * 1e6
                    pur = s_meta["purity"]
                    is_strict_cand = bool(
                        (c50 >= 0.75 or c85 >= 0.75)
                        and n50 >= 4
                        and abs(ppm) <= 5.0
                        and (pur is not None and pur >= 0.70)
                    )
                    dedup_k = rec["inchikey14"] if rec["inchikey14"] else ("NM:" + rec["name"].lower()[:40])
                    score_tuple = (
                        1 if is_strict_cand else 0,
                        round(best_c, 4),
                        round(esim, 4),
                        n50,
                        1 if rec["redistribution_class"] == "open_experimental" else 0,
                    )
                    prev = exact_best.get(dedup_k)
                    if prev is None or score_tuple > prev["_st"]:
                        exact_best[dedup_k] = {
                            "_st": score_tuple,
                            "rec": rec,
                            "s_meta": s_meta,
                            "is_strict": is_strict_cand,
                            "cos50_np": round(c50, 4),
                            "cos85_np": round(c85, 4),
                            "weighted_cos50": round(cw, 4),
                            "entropy_sim": round(esim, 4),
                            "modified_cosine": round(c50, 4),
                            "n_matched_peaks": int(n50),
                            "n_matched_ge85": int(n85),
                            "ppm_err": round(ppm, 3),
                            "delta_mz": round(qmz - rec["prec_mz"], 5),
                        }

        # Top-3 exact-mass hits
        top_exact = sorted(exact_best.values(), key=lambda x: x["_st"], reverse=True)[:3]
        exact_ik14s = set()

        for rank, h in enumerate(top_exact, 1):
            rec = h["rec"]
            sm = h["s_meta"]
            ik = rec["inchikey"]
            ik14 = rec["inchikey14"]
            if not ik14 and rec["smiles"]:
                mol = Chem.MolFromSmiles(rec["smiles"])
                if mol is not None:
                    try:
                        ik = rd_inchi.MolToInchiKey(mol)
                        ik14 = ik[:14].upper() if len(ik) >= 14 else ""
                        rec["inchikey"] = ik
                        rec["inchikey14"] = ik14
                    except Exception:
                        pass
            if ik14:
                exact_ik14s.add(ik14)
            dbs = sorted(ik14_to_dbs.get(ik14, ())) if ik14 else []
            in_pm = bool(ik14 in ik14_to_plastchem) if ik14 else False
            bio_flag, bio_reason, lmsd_cat, lmsd_mc = eval_bio_trap(rec, lmsd_ik14, decoy_ik14)
            pur = sm["purity"]
            is_strict_l2a = h["is_strict"]
            all_rows.append({
                "feature_id": q["feature_id"],
                "compound_id": q["compound_id"],
                "polarity": pol,
                "canonical_mz": round(qmz, 5),
                "canonical_rt_min": round(q["rt"], 3),
                "containers_list": q["containers"],
                "is_cross_container": q["is_cross_container"],
                "quality_grade": q["quality_grade"],
                "is_priority_1804": q["is_priority_1804"],
                "is_strict_unann_6434": q["is_strict_unann_6434"],
                "query_spectrum_id": sm["spectrum_id"],
                "query_instrument": sm["instrument"],
                "query_ce": sm["ce"],
                "query_quality_tier": sm["tier"],
                "query_precursor_purity": round(pur, 3) if pur is not None else np.nan,
                "match_type": "exact_l2a",
                "hit_rank": rank,
                "is_strict_level2a_candidate": is_strict_l2a,
                "is_strict_open_level2a": bool(is_strict_l2a and rec["redistribution_class"] == "open_experimental"),
                "source_db": rec["source_db"],
                "redistribution_class": rec["redistribution_class"],
                "lib_license": rec["license"],
                "lib_db_id": rec["db_id"],
                "candidate_name": rec["name"],
                "candidate_adduct": rec["adduct"],
                "candidate_formula": rec["formula"],
                "candidate_inchikey": rec["inchikey"],
                "candidate_inchikey14": ik14,
                "candidate_smiles": rec["smiles"],
                "candidate_ontology": rec["ontology"],
                "candidate_prec_mz": round(rec["prec_mz"], 5),
                "ppm_err": h["ppm_err"],
                "delta_mz": h["delta_mz"],
                "cos50_np": h["cos50_np"],
                "cos85_np": h["cos85_np"],
                "weighted_cos50": h["weighted_cos50"],
                "entropy_sim": h["entropy_sim"],
                "modified_cosine": h["modified_cosine"],
                "n_matched_peaks": h["n_matched_peaks"],
                "n_matched_ge85": h["n_matched_ge85"],
                "is_biological_trap_flag": bio_flag,
                "biological_trap_reason": bio_reason,
                "lmsd_category": lmsd_cat,
                "lmsd_main_class": lmsd_mc,
                "in_plastchem_or_mpleach": in_pm,
                "in_any_plastic_suspect_db": bool(len(dbs) > 0),
                "suspect_db_hits": ";".join(dbs),
            })

        # Modified-cosine analog search (|delta_mz| in (0.05, 200 Da]) using primary best spectrum
        s0, qsp0 = q["specs"][0]
        m60_i = np.where(qsp0["mzs"] >= 60.0)[0]
        if len(m60_i) >= 3:
            top_q = m60_i[np.argsort(qsp0["rel"][m60_i])[-10:]]
            cand_counts = Counter()
            for ti in top_q:
                b0 = int(round(qsp0["mzs"][ti] * 50.0))
                for b in (b0 - 1, b0, b0 + 1):
                    arr = inv.get(b)
                    if arr is not None:
                        for li in arr:
                            cand_counts[li] += 1
            # Shortlist library spectra sharing >= 3 informative fragment bins within +-200 Da
            shortlist = [li for li, cnt in cand_counts.most_common(60) if cnt >= 3]
            analog_best = {}
            for li in shortlist:
                rec = libs[li]
                dm = qmz - rec["prec_mz"]
                if abs(dm) <= 0.05 or abs(dm) > 200.0:
                    continue
                ik14 = rec["inchikey14"]
                if ik14 and ik14 in exact_ik14s:
                    continue
                lsp = rec["sp"]
                mc, nm = greedy_modified_cosine(qsp0["mzs"], qsp0["v50"], qmz, lsp["mzs"], lsp["v50"], rec["prec_mz"], tol=0.02)
                if mc < 0.70 or nm < 4:
                    continue
                dedup_k = ik14 if ik14 else ("NM:" + rec["name"].lower()[:40])
                st = (round(mc, 4), nm, 1 if rec["redistribution_class"] == "open_experimental" else 0)
                prev = analog_best.get(dedup_k)
                if prev is None or st > prev["_st"]:
                    analog_best[dedup_k] = {"_st": st, "rec": rec, "mc": round(mc, 4), "nm": int(nm), "dm": round(dm, 5)}

            top_analogs = sorted(analog_best.values(), key=lambda x: x["_st"], reverse=True)[:2]
            pur0 = s0["purity"]
            for rank, h in enumerate(top_analogs, 1):
                rec = h["rec"]
                ik = rec["inchikey"]
                ik14 = rec["inchikey14"]
                if not ik14 and rec["smiles"]:
                    mol = Chem.MolFromSmiles(rec["smiles"])
                    if mol is not None:
                        try:
                            ik = rd_inchi.MolToInchiKey(mol)
                            ik14 = ik[:14].upper() if len(ik) >= 14 else ""
                            rec["inchikey"] = ik
                            rec["inchikey14"] = ik14
                        except Exception:
                            pass
                dbs = sorted(ik14_to_dbs.get(ik14, ())) if ik14 else []
                in_pm = bool(ik14 in ik14_to_plastchem) if ik14 else False
                bio_flag, bio_reason, lmsd_cat, lmsd_mc = eval_bio_trap(rec, lmsd_ik14, decoy_ik14)
                all_rows.append({
                    "feature_id": q["feature_id"],
                    "compound_id": q["compound_id"],
                    "polarity": pol,
                    "canonical_mz": round(qmz, 5),
                    "canonical_rt_min": round(q["rt"], 3),
                    "containers_list": q["containers"],
                    "is_cross_container": q["is_cross_container"],
                    "quality_grade": q["quality_grade"],
                    "is_priority_1804": q["is_priority_1804"],
                    "is_strict_unann_6434": q["is_strict_unann_6434"],
                    "query_spectrum_id": s0["spectrum_id"],
                    "query_instrument": s0["instrument"],
                    "query_ce": s0["ce"],
                    "query_quality_tier": s0["tier"],
                    "query_precursor_purity": round(pur0, 3) if pur0 is not None else np.nan,
                    "match_type": "analog_modcos_l3",
                    "hit_rank": rank,
                    "is_strict_level2a_candidate": False,
                    "is_strict_open_level2a": False,
                    "source_db": rec["source_db"],
                    "redistribution_class": rec["redistribution_class"],
                    "lib_license": rec["license"],
                    "lib_db_id": rec["db_id"],
                    "candidate_name": rec["name"],
                    "candidate_adduct": rec["adduct"],
                    "candidate_formula": rec["formula"],
                    "candidate_inchikey": rec["inchikey"],
                    "candidate_inchikey14": ik14,
                    "candidate_smiles": rec["smiles"],
                    "candidate_ontology": rec["ontology"],
                    "candidate_prec_mz": round(rec["prec_mz"], 5),
                    "ppm_err": np.nan,
                    "delta_mz": h["dm"],
                    "cos50_np": np.nan,
                    "cos85_np": np.nan,
                    "weighted_cos50": np.nan,
                    "entropy_sim": np.nan,
                    "modified_cosine": h["mc"],
                    "n_matched_peaks": h["nm"],
                    "n_matched_ge85": np.nan,
                    "is_biological_trap_flag": bio_flag,
                    "biological_trap_reason": bio_reason,
                    "lmsd_category": lmsd_cat,
                    "lmsd_main_class": lmsd_mc,
                    "in_plastchem_or_mpleach": in_pm,
                    "in_any_plastic_suspect_db": bool(len(dbs) > 0),
                    "suspect_db_hits": ";".join(dbs),
                })

        if (qi + 1) % 1000 == 0 or (qi + 1) == len(queries):
            print(f"  Matched {qi+1:,}/{len(queries):,} features ({len(all_rows):,} candidate rows) [{time.time()-t_m:.1f}s]", flush=True)

    # 5. Save outputs & summary
    print("\n[5/5] Writing outputs & summary JSON...", flush=True)
    out_df = pd.DataFrame(all_rows)
    pq_path = os.path.join(OUT_DIR, "tier2_level2a_candidates.parquet")
    csv_path = os.path.join(OUT_DIR, "tier2_level2a_candidates.csv")
    out_df.to_parquet(pq_path, index=False)
    out_df.to_csv(csv_path, index=False, encoding="utf-8")

    ex = out_df[out_df["match_type"] == "exact_l2a"]
    ex_top1 = ex[ex["hit_rank"] == 1]
    strict_top1 = ex_top1[ex_top1["is_strict_level2a_candidate"]]
    strict_all = ex[ex["is_strict_level2a_candidate"]]
    analog = out_df[out_df["match_type"] == "analog_modcos_l3"]

    def top_examples(df_sub, n=25):
        cols = [
            "feature_id", "polarity", "canonical_mz", "canonical_rt_min", "containers_list",
            "quality_grade", "source_db", "candidate_name", "candidate_formula", "candidate_inchikey14",
            "ppm_err", "cos50_np", "cos85_np", "entropy_sim", "n_matched_peaks",
            "in_plastchem_or_mpleach", "suspect_db_hits", "is_biological_trap_flag", "biological_trap_reason",
        ]
        sub = df_sub.sort_values(
            ["in_plastchem_or_mpleach", "is_cross_container", "cos50_np", "entropy_sim"],
            ascending=[False, False, False, False],
        ).head(n)
        return json.loads(sub[cols].to_json(orient="records"))

    summary = {
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": round(time.time() - t0, 2),
        "query_scope": {
            "total_unann_plus_2drift_queried": len(queries),
            "strict_unann_6434_queried": n_strict_q,
            "priority_union_queried": n_prio_q,
        },
        "reference_libraries_indexed": {
            "total_usable_hrms_spectra": len(by_pol["Pos"]) + len(by_pol["Neg"]),
            "pos_spectra": len(by_pol["Pos"]),
            "neg_spectra": len(by_pol["Neg"]),
            "by_source_db": lib_parsed_counts,
        },
        "exact_l2a_counts": {
            "total_candidate_rows_cos065": len(ex),
            "unique_features_any_cos065": int(ex["feature_id"].nunique()),
            "unique_priority_features_any_cos065": int(ex[ex["is_priority_1804"]]["feature_id"].nunique()),
            "unique_features_strict_l2a": int(strict_all["feature_id"].nunique()),
            "unique_features_strict_l2a_open_only": int(strict_all[strict_all["is_strict_open_level2a"]]["feature_id"].nunique()),
            "unique_features_strict_l2a_readonly_nist_only": int(
                strict_all["feature_id"].nunique() - strict_all[strict_all["is_strict_open_level2a"]]["feature_id"].nunique()
            ),
            "unique_priority_features_strict_l2a": int(strict_all[strict_all["is_priority_1804"]]["feature_id"].nunique()),
            "strict_l2a_top1_in_plastchem_or_mpleach": int(strict_top1["in_plastchem_or_mpleach"].sum()),
            "strict_l2a_top1_in_any_suspect_db": int(strict_top1["in_any_plastic_suspect_db"].sum()),
            "strict_l2a_top1_biological_trap_flagged": int(strict_top1["is_biological_trap_flag"].sum()),
            "strict_l2a_top1_clean_exogenous_candidates": int((~strict_top1["is_biological_trap_flag"]).sum()),
            "strict_l2a_by_source_db": strict_top1["source_db"].value_counts().to_dict(),
        },
        "analog_modcos_l3_counts": {
            "total_analog_rows_mc070": len(analog),
            "unique_features_with_analog": int(analog["feature_id"].nunique()),
            "unique_priority_features_with_analog": int(analog[analog["is_priority_1804"]]["feature_id"].nunique()),
            "analog_in_plastchem_or_mpleach": int(analog["in_plastchem_or_mpleach"].sum()),
        },
        "top25_strict_l2a_non_bio_hits": top_examples(strict_top1[~strict_top1["is_biological_trap_flag"]], 25),
        "top20_strict_l2a_biological_trap_hits": top_examples(strict_top1[strict_top1["is_biological_trap_flag"]], 20),
    }
    sum_path = os.path.join(OUT_DIR, "tier2_summary.json")
    with open(sum_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(
        f"\nDONE in {summary['elapsed_sec']}s! "
        f"Exact L2a (>=0.65): {summary['exact_l2a_counts']['unique_features_any_cos065']:,} feats | "
        f"Strict L2a: {summary['exact_l2a_counts']['unique_features_strict_l2a']:,} feats "
        f"(open={summary['exact_l2a_counts']['unique_features_strict_l2a_open_only']:,}, "
        f"PlastChem/MPLEACH={summary['exact_l2a_counts']['strict_l2a_top1_in_plastchem_or_mpleach']:,}, "
        f"BioTrap={summary['exact_l2a_counts']['strict_l2a_top1_biological_trap_flagged']:,}) | "
        f"Analogs (>=0.70): {summary['analog_modcos_l3_counts']['unique_features_with_analog']:,} feats",
        flush=True,
    )


if __name__ == "__main__":
    main()
