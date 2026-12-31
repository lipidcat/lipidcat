#!/usr/bin/env python3
"""
Master Case-Study Screening & Verification Runner for Lipid CAT v0.3.2.

Runs exact RT-free screening + container provenance + blank-vs-sample +
biological-lipid safety audits across our 6 verified external container-documented datasets:
  1. ST004229      (Corning PYREX Borosilicate Glass 99502-10, Q Exactive HF-X, Pos+Neg, ExBlank+Sample+mwTab)
  2. ST002283      (Eppendorf 2 mL LoBind + Fresh Eppendorf Folch, Orbitrap ID-X, Pos+Neg, Sample+QC+mwTab)
  3. MTBLS13880    (Eppendorf Tubes MeOH/MTBE/CHCl3, Q Exactive HF, Pos+Neg, ProcessBlank AB vs Solvent1 vs Sample + 721-lipid MAF)
  4. MSV000088283  (Eppendorf Safe-Lock -> Glass Vials EtOH/IPA, AB Sciex TripleTOF 6600 Q-TOF, Pos+Neg MGF + Quant CSV w/ Blanks/Pools/Samples)
  5. MTBLS291      (4 mL Glass Vials MTBE, Bruker maXis UHR-Q-TOF, Pos+Neg + Pos/Neg MAFs)
  6. MSV000084102  (Thermo Scientific Vial Caps/Septa C4000-53G ++++ / C4000-54G,54A ++ / C5000-54Y + vs no_cap, Q Exactive Pos DDA)
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT))
import screen_lipidcat as slc

PROTON = 1.007276466621
NH4 = 18.034374
NA = 22.989218
FORMATE = 44.998201


def _parse_float(s: Any) -> Optional[float]:
    if s is None:
        return None
    try:
        v = float(str(s).strip())
        return None if math.isnan(v) else v
    except ValueError:
        return None


# ---------------------------------------------------------------------------
# Biological-Lipid Safety Audit Helpers (mwTab / MAF / Annotated Features)
# ---------------------------------------------------------------------------

def load_mwtab_lipids(mwtab_path: Path, analysis_indices: Sequence[int]) -> List[Dict[str, Any]]:
    """
    Extract annotated lipid entries (name, pol, target_mzs, rt_min) from Metabolomics Workbench mwTab JSON.
    Note: ST004229 gives neutral 'Calc Mass' + 'BaseRt', so we generate common lipid adducts
    ([M+H]+, [M+NH4]+, [M+Na]+ in Pos; [M-H]-, [M+HCOO]- in Neg). ST002283 gives exact 'CalcMz' + 'BaseRt' or 'RT'.
    """
    with open(mwtab_path, "rt", encoding="utf-8") as fh:
        doc = json.load(fh)
    analyses = doc if isinstance(doc, list) else list(doc.values())
    lipids: List[Dict[str, Any]] = []
    for idx in analysis_indices:
        a = analyses[idx]
        ion = str(a.get("MS", {}).get("ION_MODE", "")).upper()
        pol = 0 if "POS" in ion else 1
        md = a.get("MS_METABOLITE_DATA", {})
        for row in md.get("Metabolites", []):
            name = str(row.get("Metabolite", "")).strip()
            if not name:
                continue
            rt = (
                _parse_float(row.get("BaseRt"))
                or _parse_float(row.get("RT [min]"))
                or _parse_float(row.get("RT"))
                or _parse_float(row.get("Retention Time"))
            )
            calc_mz = _parse_float(row.get("CalcMz")) or _parse_float(row.get("m/z"))
            calc_mass = _parse_float(row.get("Calc Mass")) or _parse_float(row.get("Molecular Weight"))
            target_mzs: List[Tuple[str, float]] = []
            if calc_mz is not None and calc_mz > 0:
                target_mzs.append(("CalcMz", calc_mz))
            elif calc_mass is not None and calc_mass > 0:
                if pol == 0:
                    target_mzs.append(("[M+H]+", calc_mass + PROTON))
                    target_mzs.append(("[M+NH4]+", calc_mass + NH4))
                    target_mzs.append(("[M+Na]+", calc_mass + NA))
                else:
                    target_mzs.append(("[M-H]-", calc_mass - PROTON))
                    target_mzs.append(("[M+HCOO]-", calc_mass + FORMATE))
            if target_mzs:
                lipids.append(
                    {
                        "name": name,
                        "pol": pol,
                        "rt": rt,
                        "target_mzs": target_mzs,
                        "lipid_class": str(row.get("Class", "")).strip(),
                    }
                )
    return lipids


def load_maf_lipids(maf_path: Path, pol: int) -> List[Dict[str, Any]]:
    """Extract named lipid entries from MetaboLights MAF TSV."""
    lipids: List[Dict[str, Any]] = []
    with open(maf_path, "rt", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            name = (row.get("metabolite_identification") or "").strip()
            if not slc.is_named(name):
                continue
            mz = _parse_float(row.get("mass_to_charge"))
            rt = _parse_float(row.get("retention_time"))
            if mz is not None and mz > 0:
                # Some MAFs store RT in seconds (e.g., > 60) vs minutes
                lipids.append(
                    {
                        "name": name,
                        "pol": pol,
                        "rt": rt,
                        "target_mzs": [("MAF_mz", mz)],
                        "lipid_class": (row.get("chemical_formula") or "").strip(),
                    }
                )
    return lipids


def run_biolipid_safety_audit(
    engine: slc.LipidCatEngine,
    spectra: Sequence[slc.QuerySpectrum],
    lipids: Sequence[Dict[str, Any]],
    ppm: float = 10.0,
    rt_tol_min: float = 0.35,
    rt_in_seconds_auto: bool = True,
) -> Dict[str, Any]:
    """
    Match annotated biological lipids to real experimental MS2 spectra (in biological samples)
    by precursor m/z (±10 ppm) and RT (±rt_tol_min, if available), then screen every matched
    experimental MS2 spectrum against Lipid CAT v0.3.2 (both Spectrum Search and Table Screen).
    Checks whether ANY real biological lipid was wrongly marked `remove` vs properly kept/flagged/reviewed!
    """
    # Filter to biological sample spectra (exclude pure blanks if groups are labeled)
    bio_spectra = [s for s in spectra if s.sample_group not in ("blank", "solvent_blank")]
    if not bio_spectra:
        bio_spectra = list(spectra)

    # Auto-detect if lipid RTs look like seconds vs minutes
    lipid_rts = [l["rt"] for l in lipids if l["rt"] is not None]
    spec_rts = [s.rt for s in bio_spectra if s.rt is not None]
    scale_rt = 1.0
    if rt_in_seconds_auto and lipid_rts and spec_rts:
        if max(lipid_rts) > 120.0 and max(spec_rts) <= 90.0:
            scale_rt = 1.0 / 60.0

    # Index bio spectra by polarity sorted by m/z for fast lookup
    by_pol: Dict[int, Tuple[np.ndarray, List[slc.QuerySpectrum]]] = {}
    for pol in (0, 1):
        sub = [s for s in bio_spectra if s.pol == pol]
        sub.sort(key=lambda s: s.mz)
        by_pol[pol] = (np.array([s.mz for s in sub], dtype=np.float64), sub)

    lipids_total = len(lipids)
    lipids_with_ms2 = 0
    lipids_matched_lcat_85 = []
    lipids_matched_lcat_50 = []
    verdict_counts_search = Counter()
    verdict_counts_table_named = Counter()
    removed_bio_lipids = []
    flagged_bio_lipids = []
    reviewed_bio_lipids = []

    for lip in lipids:
        pol = lip["pol"]
        mzs_arr, sub_specs = by_pol[pol]
        if mzs_arr.size == 0:
            continue
        lip_rt = lip["rt"] * scale_rt if lip["rt"] is not None else None
        matched_specs: List[Tuple[str, float, slc.QuerySpectrum]] = []
        for add_label, tmz in lip["target_mzs"]:
            d = tmz * ppm * 1e-6
            lo = int(np.searchsorted(mzs_arr, tmz - d, side="left"))
            hi = int(np.searchsorted(mzs_arr, tmz + d, side="right"))
            for k in range(lo, hi):
                sp = sub_specs[k]
                if lip_rt is not None and sp.rt is not None:
                    if abs(sp.rt - lip_rt) > rt_tol_min:
                        continue
                matched_specs.append((add_label, tmz, sp))
        if not matched_specs:
            continue
        lipids_with_ms2 += 1

        # Screen matched MS2 spectra (pick highest-cosine Lipid CAT hit across matched scans of this lipid)
        best_res = None
        best_sp = None
        best_add = ""
        best_cos = -1.0
        for add_label, _tmz, sp in matched_specs[:25]:
            r85 = engine.search_one(sp, min_mz=85.0, ppm=ppm, tol=0.02, scope="extended", include_std=True)
            top_cos = r85["hits"][r85["decisive"]].cosine if r85["decisive"] >= 0 else (r85["hits"][0].cosine if r85["hits"] else 0.0)
            if top_cos > best_cos or best_res is None:
                best_cos = top_cos
                best_res = r85
                best_sp = sp
                best_add = add_label

        v = best_res["verdict"]
        verdict_counts_search[v] += 1

        # Also check exact screen.ts behavior when table row carries this lipid's name!
        row_for_screen = [
            {
                "label": lip["name"],
                "name": lip["name"],
                "mz": best_sp.mz,
                "pol": pol,
                "ms2": [(best_sp.peaks_mz, best_sp.peaks_int)],
            }
        ]
        t_res = engine.screen_rows(row_for_screen, pol=pol, ppm=ppm)["results"][0]
        verdict_counts_table_named[f"{t_res['verdict_name']} ({t_res['reason_name']})"] += 1

        if v in ("remove", "flag", "review") and best_res["decisive"] >= 0:
            h = best_res["hits"][best_res["decisive"]]
            hinfo = engine.hit_info(h)
            frags = engine.overlapping_fragments(best_sp, h, min_mz=85.0, top_k=5)
            item = {
                "annotated_lipid": lip["name"],
                "adduct_matched": best_add,
                "pol": "Pos" if pol == 0 else "Neg",
                "lipid_rt": round(lip_rt, 3) if lip_rt is not None else None,
                "query_mz": round(best_sp.mz, 5),
                "query_rt": round(best_sp.rt, 3) if best_sp.rt is not None else None,
                "search_verdict": v,
                "table_named_verdict": t_res["verdict_name"],
                "table_named_reason": t_res["reason_name"],
                "lcat_id": hinfo["feature_id"],
                "lcat_name": hinfo["short_name"],
                "lcat_category": hinfo["category_label"],
                "lcat_action": hinfo["action"],
                "lcat_level": hinfo["level"],
                "lcat_containers": hinfo["containers_str"],
                "ppm": round(h.ppm, 2),
                "cosine_85": round(h.cosine, 4),
                "matched_peaks_85": h.matched,
                "top_fragments": frags,
            }
            if v == "remove":
                removed_bio_lipids.append(item)
                lipids_matched_lcat_85.append(item)
            elif v == "flag":
                flagged_bio_lipids.append(item)
                lipids_matched_lcat_85.append(item)
            elif v == "review":
                reviewed_bio_lipids.append(item)

    return {
        "annotated_lipids_total": lipids_total,
        "annotated_lipids_linked_to_bio_ms2": lipids_with_ms2,
        "rt_scale_applied": scale_rt,
        "rt_tol_min": rt_tol_min,
        "spectrum_search_verdicts_min85": dict(verdict_counts_search),
        "table_screen_named_verdicts_min85": dict(verdict_counts_table_named),
        "n_wrongly_marked_remove_in_spectrum_search": len(removed_bio_lipids),
        "n_protected_keep_and_flag": len(flagged_bio_lipids),
        "n_weak_review": len(reviewed_bio_lipids),
        "removed_cases": removed_bio_lipids,
        "flagged_cases": flagged_bio_lipids,
        "reviewed_cases_top10": reviewed_bio_lipids[:10],
    }


# ---------------------------------------------------------------------------
# Dataset Runners
# ---------------------------------------------------------------------------

def run_st004229(engine: slc.LipidCatEngine) -> Dict[str, Any]:
    print("\n=== Running ST004229 (Corning PYREX Borosilicate Glass 99502-10) ===", flush=True)
    d = DATA_DIR / "ST004229"
    manifest_files = [
        (d / "m24-L079-Shinde-ExBlank-1-inj-1-Pos.mzML", 0, "blank"),
        (d / "m24-L079-Shinde-ExBlank-1-inj-2-Pos.mzML", 0, "blank"),
        (d / "m24-L079-Shinde-Control-1-Pos.mzML", 0, "sample"),
        (d / "m24-L079-Shinde-Control-2-Pos.mzML", 0, "sample"),
        (d / "m24-L079-Shinde-ExBlank-1-inj-1-Neg.mzML", 1, "blank"),
        (d / "m24-L079-Shinde-Control-1-Neg.mzML", 1, "sample"),
    ]
    spectra: List[slc.QuerySpectrum] = []
    fstats = []
    for p, pol, grp in manifest_files:
        sp, st = slc.parse_mzml(str(p), default_pol=pol, sample_group=grp)
        spectra.extend(sp)
        fstats.append(st)
        print(f"  parsed {p.name}: {st['spectra_parsed']} MS2 ({st['pos']} Pos, {st['neg']} Neg)", flush=True)

    meta = {
        "study_id": "ST004229",
        "repository": "Metabolomics Workbench",
        "title": "Hippuric Acid Macrophage Lipidomics (Wistar Institute, Cell Reports 2026)",
        "doi": "10.1016/j.celrep.2025.116749",
        "stated_container": "Corning PYREX Borosilicate Glass Tubes w/ PTFE-lined Caps (Fisher 99502-10 & 999815)",
        "container_class": "Glass (Corning PYREX)",
        "extraction": "CHCl3/MeOH/0.88% NaCl (2:1:1) Folch",
        "instrument": "Thermo Q Exactive HF-X Orbitrap (Vanquish Accucore C30)",
        "matrix": "Mouse BMDMs + Extraction Blanks",
    }
    rep = slc.analyze_spectra_collection(engine, spectra, meta)
    rep["file_parse_stats"] = fstats

    # Biological-lipid safety audit via mwTab (921 Pos + 273 Neg named lipids)
    lipids = load_mwtab_lipids(d / "ST004229_mwtab.json", [0, 1])
    rep["biolipid_safety_audit"] = run_biolipid_safety_audit(engine, spectra, lipids, ppm=10.0, rt_tol_min=0.35)
    return rep


def run_st002283(engine: slc.LipidCatEngine) -> Dict[str, Any]:
    print("\n=== Running ST002283 (Eppendorf 2 mL LoBind + Fresh Eppendorf Folch) ===", flush=True)
    d = DATA_DIR / "ST002283"
    manifest_files = [
        (d / "D1_TF_A_Lip_Pos.mzML", 0, "sample"),
        (d / "D1_TF_B_Lip_Pos.mzML", 0, "sample"),
        (d / "QC_Lip_Pos.mzML", 0, "qc"),
        (d / "D1_TF_A_Lip_Neg.mzML", 1, "sample"),
        (d / "D1_TF_B_Lip_Neg.mzML", 1, "sample"),
        (d / "QC_Lip_Neg.mzML", 1, "qc"),
    ]
    spectra: List[slc.QuerySpectrum] = []
    fstats = []
    for p, pol, grp in manifest_files:
        sp, st = slc.parse_mzml(str(p), default_pol=pol, sample_group=grp)
        spectra.extend(sp)
        fstats.append(st)
        print(f"  parsed {p.name}: {st['spectra_parsed']} MS2 ({st['pos']} Pos, {st['neg']} Neg)", flush=True)

    meta = {
        "study_id": "ST002283",
        "repository": "Metabolomics Workbench",
        "title": "ForensOMICS Human Bone Lipidomics (UCLan / Northumbria, eLife 2022)",
        "doi": "10.7554/eLife.83658",
        "stated_container": "Eppendorf 2 mL Protein LoBind + Fresh Eppendorf PP Tubes -> Glass Autosampler Vials",
        "container_class": "Polypropylene (Eppendorf)",
        "extraction": "2:1 CHCl3:MeOH Folch (2x re-extraction in Eppendorf tubes)",
        "instrument": "Thermo Orbitrap ID-X Tribrid (Vanquish AcquireX DDA)",
        "matrix": "Human Bone Extracts + Pooled QCs",
    }
    rep = slc.analyze_spectra_collection(engine, spectra, meta)
    rep["file_parse_stats"] = fstats

    # Biological-lipid safety audit via mwTab Analyses 2 (826 Pos) & 3 (186 Neg)
    lipids = load_mwtab_lipids(d / "ST002283_mwtab.json", [2, 3])
    rep["biolipid_safety_audit"] = run_biolipid_safety_audit(engine, spectra, lipids, ppm=10.0, rt_tol_min=0.5)
    return rep


def run_mtbls13880(engine: slc.LipidCatEngine) -> Dict[str, Any]:
    print("\n=== Running MTBLS13880 (Eppendorf Tubes, 3-Way Blank Design) ===", flush=True)
    d = DATA_DIR / "MTBLS13880"
    manifest_files = [
        (d / "POS_Cre_AB.mzML", 0, "blank"),              # Process extraction blank in Eppendorf
        (d / "POS_Cre_Solvent1.mzML", 0, "solvent_blank"), # Unprocessed reconstitution solvent
        (d / "POS_Cre_activated01.mzML", 0, "sample"),     # Biological sample
        (d / "NEG_Cre_AB.mzML", 1, "blank"),
        (d / "NEG_Cre_Solvent1.mzML", 1, "solvent_blank"),
        (d / "NEG_Cre_activated01.mzML", 1, "sample"),
    ]
    spectra: List[slc.QuerySpectrum] = []
    fstats = []
    for p, pol, grp in manifest_files:
        sp, st = slc.parse_mzml(str(p), default_pol=pol, sample_group=grp)
        spectra.extend(sp)
        fstats.append(st)
        print(f"  parsed {p.name}: {st['spectra_parsed']} MS2 ({st['pos']} Pos, {st['neg']} Neg)", flush=True)

    meta = {
        "study_id": "MTBLS13880",
        "repository": "MetaboLights",
        "title": "B Cell PexRAP Ether Lipidomics (Vanderbilt / WashU, eLife 2026)",
        "doi": "10.7554/eLife.104580",
        "stated_container": "Eppendorf Tubes (MeOH/MTBE/CHCl3 1.3:1:1; supernatant dried under N2 in clean Eppendorf tube)",
        "container_class": "Polypropylene (Eppendorf)",
        "extraction": "MeOH/MTBE/CHCl3 (1.3:1:1) single-phase + N2 evaporation in Eppendorf tube",
        "instrument": "Thermo Q Exactive HF Orbitrap (Vanquish BEH C18)",
        "matrix": "Mouse Primary B Lymphocytes + Process Blank (AB) + Unprocessed Solvent Blank (Solvent1)",
    }
    rep = slc.analyze_spectra_collection(engine, spectra, meta)
    rep["file_parse_stats"] = fstats

    # 3-Way Blank Deconvolution: Process Blank (AB) vs Unprocessed Solvent (Solvent1) vs Sample
    three_way = {
        "process_blank_AB_only_unique": [],
        "process_blank_AB_and_sample_NOT_solvent": [],
        "all_three_AB_Solvent_Sample": [],
        "solvent_only_unique": [],
        "sample_only_unique": [],
        "scan_rates_by_group": {},
    }
    for u in rep["all_unique_hits"]:
        gc = u["group_scan_counts"]
        in_ab = gc.get("blank", 0) > 0
        in_sol = gc.get("solvent_blank", 0) > 0
        in_smp = gc.get("sample", 0) > 0
        tag = {
            "feature_id": u["feature_id"],
            "name": u["short_name"],
            "category": u["category"],
            "action": u["action"],
            "containers": u["containers_str"],
            "cos85": u["cosine_85"],
            "mp85": u["matched_peaks_85"],
            "counts": gc,
        }
        if in_ab and not in_sol and in_smp:
            three_way["process_blank_AB_and_sample_NOT_solvent"].append(tag)
        elif in_ab and not in_sol and not in_smp:
            three_way["process_blank_AB_only_unique"].append(tag)
        elif in_ab and in_sol and in_smp:
            three_way["all_three_AB_Solvent_Sample"].append(tag)
        elif in_sol and not in_ab and not in_smp:
            three_way["solvent_only_unique"].append(tag)
        elif in_smp and not in_ab and not in_sol:
            three_way["sample_only_unique"].append(tag)
    rep["three_way_blank_deconvolution"] = three_way

    # Biological-lipid safety audit via 721-lipid Pos MAF
    lipids = load_maf_lipids(d / "m_MTBLS13880_pos_maf.tsv", pol=0)
    rep["biolipid_safety_audit"] = run_biolipid_safety_audit(engine, spectra, lipids, ppm=10.0, rt_tol_min=0.35)
    return rep


def run_mtbls291(engine: slc.LipidCatEngine) -> Dict[str, Any]:
    print("\n=== Running MTBLS291 (4 mL Glass Vials, Bruker maXis UHR-Q-TOF) ===", flush=True)
    d = DATA_DIR / "MTBLS291"
    manifest_files = [
        (d / "Cel_Pos_01.mzML", 0, "sample"),
        (d / "Cel_Pos_02.mzML", 0, "sample"),
        (d / "Cel_Neg_01.mzML", 1, "sample"),
        (d / "Cel_Neg_02.mzML", 1, "sample"),
    ]
    spectra: List[slc.QuerySpectrum] = []
    fstats = []
    for p, pol, grp in manifest_files:
        sp, st = slc.parse_mzml(str(p), default_pol=pol, sample_group=grp)
        spectra.extend(sp)
        fstats.append(st)
        print(f"  parsed {p.name}: {st['spectra_parsed']} MS2 ({st['pos']} Pos, {st['neg']} Neg)", flush=True)

    meta = {
        "study_id": "MTBLS291",
        "repository": "MetaboLights",
        "title": "LipidFrag C. elegans Lipidome (Helmholtz Zentrum München, PLOS ONE 2017)",
        "doi": "10.1371/journal.pone.0172311",
        "stated_container": "4 mL Glass Vials (MTBE upper-phase extraction)",
        "container_class": "Glass (4 mL Glass Vials)",
        "extraction": "MTBE biphasic extraction into 4 mL glass vials",
        "instrument": "Bruker maXis UHR-Q-TOF (Waters Cortecs C18 AutoMS/MS)",
        "matrix": "C. elegans Total Lipid Extract",
    }
    rep = slc.analyze_spectra_collection(engine, spectra, meta)
    rep["file_parse_stats"] = fstats

    lipids = load_maf_lipids(d / "m_MTBLS291_pos_maf.tsv", pol=0) + load_maf_lipids(d / "m_MTBLS291_neg_maf.tsv", pol=1)
    rep["biolipid_safety_audit"] = run_biolipid_safety_audit(engine, spectra, lipids, ppm=10.0, rt_tol_min=0.5)
    return rep


def run_msv000088283(engine: slc.LipidCatEngine) -> Dict[str, Any]:
    print("\n=== Running MSV000088283 (Safe-Lock Eppendorf -> Glass Vials, AB Sciex TripleTOF 6600 Q-TOF) ===", flush=True)
    d = DATA_DIR / "MSV000088283"
    pos_specs, st_pos = slc.parse_mgf(str(d / "CARA_C18_pos.mgf"), default_pol=0, sample_group="aligned_feature")
    neg_specs, st_neg = slc.parse_mgf(str(d / "CARA_C18_neg.mgf"), default_pol=1, sample_group="aligned_feature")
    print(f"  parsed Pos MGF: {st_pos['spectra_parsed']}, Neg MGF: {st_neg['spectra_parsed']}", flush=True)

    meta = {
        "study_id": "MSV000088283",
        "repository": "MassIVE / GNPS",
        "title": "Human Scalp Sebum/Lipid Metabolomics (Dorrestein Lab, mSystems 2023)",
        "doi": "10.1128/msystems.00356-23",
        "stated_container": "Safe-Lock Eppendorf Tubes (EtOH + 2x IPA in Eppendorf ThermoMixer) -> Glass LC-MS Vials",
        "container_class": "Polypropylene (Eppendorf Safe-Lock -> Glass Vial)",
        "extraction": "500 uL EtOH + 2x 500 uL IPA in Safe-Lock Eppendorf tubes; 100 uL to glass vials",
        "instrument": "AB Sciex TripleTOF 6600 Q-TOF (C18 RP, MZmine FBMN Pos & Neg)",
        "matrix": "Human Scalp Swabs (74 Volunteers + 30 Pooled QCs + 6 Unused-Swab Extraction Blanks)",
    }
    rep = slc.analyze_spectra_collection(engine, pos_specs + neg_specs, meta)
    rep["file_parse_stats"] = [st_pos, st_neg]

    # Exact Web App screen.ts Table Screening on Pos & Neg MZmine Quant CSV + MGF + Blank-vs-Sample Area Enrichment!
    table_audits = {}
    for pol_lbl, pol_int, csv_fn, specs in [
        ("Pos", 0, "CARA_C18_pos_quant.csv", pos_specs),
        ("Neg", 1, "CARA_C18_neg_quant.csv", neg_specs),
    ]:
        rows, tinfo = slc.parse_feature_table_file(str(d / csv_fn))
        linked = slc.link_spectra_to_rows(rows, specs)
        sres = engine.screen_rows(rows, pol=pol_int, ppm=10.0)
        # Compute Blank vs Sample intensity enrichment from quant CSV columns!
        raw_headers = list(rows[0]["raw"].keys()) if rows else []
        blank_cols = [c for c in raw_headers if "blank" in c.lower() and "peak area" in c.lower()]
        pool_cols = [c for c in raw_headers if "pool" in c.lower() and "peak area" in c.lower()]
        sample_cols = [
            c for c in raw_headers
            if "peak area" in c.lower() and c not in blank_cols and c not in pool_cols
        ]
        blank_enriched_hits = []
        hit_blank_ratios = []
        nonhit_blank_ratios = []
        for row, r in zip(rows, sres["results"]):
            if not blank_cols or not sample_cols:
                continue
            bvals = [_parse_float(row["raw"].get(c)) or 0.0 for c in blank_cols]
            svals = [_parse_float(row["raw"].get(c)) or 0.0 for c in sample_cols]
            bmean = float(np.mean(bvals)) if bvals else 0.0
            smean = float(np.mean(svals)) if svals else 0.0
            b_det = sum(1 for v in bvals if v > 0)
            s_det = sum(1 for v in svals if v > 0)
            ratio = (bmean / smean) if smean > 0 else (999.0 if bmean > 0 else 0.0)
            if r["verdict_name"] in ("remove", "flag"):
                hit_blank_ratios.append((ratio, b_det, bmean, smean))
                finfo = engine.feat_info(r["feat"])
                blank_enriched_hits.append(
                    {
                        "row_id": r["label"],
                        "mz": round(r["mz"], 5),
                        "rt": row["rt"],
                        "verdict": r["verdict_name"],
                        "feature_id": finfo["feature_id"],
                        "name": finfo["short_name"],
                        "category": finfo["category_label"],
                        "action": finfo["action"],
                        "containers": finfo["containers_str"],
                        "cosine_85": round(r["cosine"], 4),
                        "matched_85": r["matched"],
                        "blank_detected": f"{b_det}/{len(blank_cols)}",
                        "sample_detected": f"{s_det}/{len(sample_cols)}",
                        "blank_mean_area": round(bmean, 1),
                        "sample_mean_area": round(smean, 1),
                        "blank_to_sample_ratio": round(ratio, 3),
                    }
                )
            elif r["has_ms2"]:
                nonhit_blank_ratios.append((ratio, b_det, bmean, smean))

        blank_enriched_hits.sort(key=lambda x: (-x["blank_to_sample_ratio"], -x["cosine_85"]))
        hit_in_blank_pct = (
            100.0 * sum(1 for _, bd, _, _ in hit_blank_ratios if bd > 0) / len(hit_blank_ratios)
            if hit_blank_ratios
            else 0.0
        )
        nonhit_in_blank_pct = (
            100.0 * sum(1 for _, bd, _, _ in nonhit_blank_ratios if bd > 0) / len(nonhit_blank_ratios)
            if nonhit_blank_ratios
            else 0.0
        )
        hit_ge1_pct = (
            100.0 * sum(1 for rt_, _, _, _ in hit_blank_ratios if rt_ >= 0.5) / len(hit_blank_ratios)
            if hit_blank_ratios
            else 0.0
        )
        nonhit_ge1_pct = (
            100.0 * sum(1 for rt_, _, _, _ in nonhit_blank_ratios if rt_ >= 0.5) / len(nonhit_blank_ratios)
            if nonhit_blank_ratios
            else 0.0
        )
        table_audits[pol_lbl] = {
            "table_info": tinfo,
            "linked_ms2_rows": linked,
            "rows": sres["rows"],
            "with_ms2_usable85": sres["with_ms2"],
            "unproven_mz_only": sres["unproven"],
            "chance_expected_mz_only": round(sres["chance"], 2),
            "verdict_counts": sres["counts"],
            "n_blank_cols": len(blank_cols),
            "n_pool_cols": len(pool_cols),
            "n_sample_cols": len(sample_cols),
            "confirmed_hits_detected_in_blank_pct": round(hit_in_blank_pct, 1),
            "nonhit_ms2_detected_in_blank_pct": round(nonhit_in_blank_pct, 1),
            "confirmed_hits_blank_to_sample_ge_0_5_pct": round(hit_ge1_pct, 1),
            "nonhit_ms2_blank_to_sample_ge_0_5_pct": round(nonhit_ge1_pct, 1),
            "confirmed_hit_quant_details": blank_enriched_hits,
        }
        print(
            f"  [screen.ts {pol_lbl}] rows={sres['rows']}, linked={linked}, verdicts={sres['counts']}, "
            f"hits_in_blank={hit_in_blank_pct:.1f}% vs nonhits={nonhit_in_blank_pct:.1f}%",
            flush=True,
        )
    rep["mzmine_table_screening"] = table_audits
    return rep


def run_msv000084102(engine: slc.LipidCatEngine) -> Dict[str, Any]:
    print("\n=== Running MSV000084102 (Direct Labware Positive Control: Thermo Vial Caps/Septa) ===", flush=True)
    d = DATA_DIR / "MSV000084102"
    cap_files = [
        ("C4000-53G (++++) rep1", d / "Blank_RB2_10_1_C4000-53G.mzML", "cap_high"),
        ("C4000-53G (++++) rep2", d / "Blank_RB2_10_2_C4000-53G.mzML", "cap_high"),
        ("C4000-54G (++)", d / "Blank_RB5_C4000-54G.mzML", "cap_med"),
        ("C4000-54A (++)", d / "Blank_RB6_C4000-54A.mzML", "cap_med"),
        ("C5000-54Y (+)", d / "Blank_RB4_C5000-54Y.mzML", "cap_low"),
        ("no_cap control 1", d / "Blank_RB8_Blank_no_cap.mzML", "no_cap"),
        ("no_cap control 2", d / "Blank_RB2_10_2_no_cap.mzML", "no_cap"),
    ]
    all_spectra: List[slc.QuerySpectrum] = []
    fstats = []
    per_file_summary = []
    for label, p, grp in cap_files:
        sp, st = slc.parse_mzml(str(p), default_pol=0, sample_group=grp)
        all_spectra.extend(sp)
        fstats.append(st)
        sub_rep = slc.analyze_spectra_collection(engine, sp, {"study_id": label})
        per_file_summary.append(
            {
                "label": label,
                "file": p.name,
                "group": grp,
                "ms2_total": st["spectra_parsed"],
                "usable_85": sub_rep["spectra_summary"]["usable_spectra_min85"],
                "confirmed_scans_85": sub_rep["scan_level_hits"]["confirmed_total_min85"],
                "confirmed_rate_pct": sub_rep["scan_level_hits"]["confirmed_rate_pct_of_usable85"],
                "unique_features_85": sub_rep["unique_feature_hits"]["total_unique_confirmed_min85"],
                "unique_features_85_mp3": sub_rep["unique_feature_hits"]["total_unique_confirmed_min85_mp3"],
                "categories": sub_rep["unique_feature_hits"]["categories_min85"],
                "top_hits": [
                    f"{u['short_name']} ({u['feature_id']}, cos={u['cosine_85']:.2f}, mp={u['matched_peaks_85']}, n={u['n_matched_scans']})"
                    for u in sub_rep["forensic_top_annotated_and_multipeak"][:5]
                ],
            }
        )
        print(
            f"  {label:24s}: MS2={st['spectra_parsed']:4d}, hits={sub_rep['scan_level_hits']['confirmed_total_min85']:3d} scans "
            f"({sub_rep['scan_level_hits']['confirmed_rate_pct_of_usable85']:5.1f}%), unique={sub_rep['unique_feature_hits']['total_unique_confirmed_min85']:3d} "
            f"(mp>=3: {sub_rep['unique_feature_hits']['total_unique_confirmed_min85_mp3']:2d})",
            flush=True,
        )

    meta = {
        "study_id": "MSV000084102",
        "repository": "MassIVE / GNPS",
        "title": "GNPS ThermoFisher Vial Caps/Septa Leachables Positive Control (Dorrestein Lab)",
        "doi": "MSV000084102",
        "stated_container": "Thermo Scientific National Vial Caps/Septa: C4000-53G (++++), C4000-54G/54A (++), C5000-54Y (+) vs no_cap Controls",
        "container_class": "Positive Control (Vial Caps/Septa vs no_cap)",
        "extraction": "Pure solvent exposed to graded PTFE/silicone vial caps vs no_cap",
        "instrument": "Thermo Q Exactive Orbitrap (Pos DDA)",
        "matrix": "Pure Solvent + Vial Cap Leachables (Zero Biological Matrix)",
    }
    rep = slc.analyze_spectra_collection(engine, all_spectra, meta)
    rep["file_parse_stats"] = fstats
    rep["per_cap_dose_response"] = per_file_summary
    return rep


RUNNERS = {
    "ST004229": run_st004229,
    "ST002283": run_st002283,
    "MTBLS13880": run_mtbls13880,
    "MTBLS291": run_mtbls291,
    "MSV000088283": run_msv000088283,
    "MSV000084102": run_msv000084102,
}


def main():
    targets = sys.argv[1:] if len(sys.argv) > 1 else list(RUNNERS.keys())
    engine = slc.LipidCatEngine()
    for sid in targets:
        rep = RUNNERS[sid](engine)
        out_json = OUT_DIR / f"{sid}_audit.json"
        out_md = OUT_DIR / f"{sid}_audit.md"
        with open(out_json, "wt", encoding="utf-8") as fh:
            json.dump(rep, fh, indent=2)
        md = slc.format_forensic_markdown(rep)
        with open(out_md, "wt", encoding="utf-8") as fh:
            fh.write(md + "\n")
        print(f"Saved {out_json} and {out_md}", flush=True)


if __name__ == "__main__":
    main()
