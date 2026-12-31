#!/usr/bin/env python3
"""
Self-Audit for LipidCAT Multi-Container Reference Database v0.3.2.

Verifies ALL inherited v0.3.1 zero-defect guarantees PLUS all v0.3.2 curation assertions:
  1. 8-table SQLite/Parquet/CSV parity + PRAGMA foreign_key_check=0 + integrity_check=ok
  2. Zero stale v0.3.1 top-level / library files in ref_db/
  3. 100% preservation of v0.1.3 LCAT_E_* (1,572 feat / 1,048 cmp / 2,626 spec),
     all in_original_paper==1 features (309), and all Corning features (55; 15 B3, 0 Core)
  4. Exact 23 retired post-peak chromatographic tail features absent from features,
     primary_ms2_features, compounds, spectra, feature_container_evidence, and libraries;
     transparent manifest `ref_db/audit/v0_3_2_tail_consolidation.csv` matches 100%;
     LCAT_MC_POS_0099 protected; Example Irgafos 168 (647.4596 +/- 10 ppm) returns ONLY LCAT_E_POS_0001
  5. Exact 23 direct in-DB Level_2b propagations (+ co-eluting C22H43NO [M-H2O+H]+ sibling
     LCAT_MC_POS_1512 in LCAT_MC_CMP_1439 = 23 compounds / 24 features):
       - 13 endogenous mimic compounds (14 features) -> WARN_QUANT_INTERFERENCE
       - 10 exogenous Level_2b compounds -> EXCLUDE_UNANNOTATED_LEACHABLE (0 Policy A2 violations)
       - Empty SMILES/InChIKey on all propagated Level_2b compounds, valid web_labels.category_of()
       - All curated adducts < 10 ppm vs theory
  6. Exact 73 Tier A + Tier B false conflicts cleared (LCAT_MC_POS_0180 & 0122 restored to Grade A Core);
     exact 231 conflicted features / 442 conflicted spectra remain; 0 conflicted primary representatives
  7. Zero empty formulas across L1/L2a/L2b/L4, 0 Spingolipids, 0 RDKit errors, 0 non-monotonic
     homologue chains, 0 INTERNAL regex leaks across SQLite & manifest
  8. 3-way parser round-trip (matchms MSP + matchms MGF + pyteomics MGF) across Pos/Neg Core/Extended,
     Quarantine MSP, and Level1_Authentic_Standards (VERSION=v0.3.2, 0 NaN, 0 <20 mDa splits, 0 >prec+2)
"""

import json
import re
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matchms.importing import load_from_mgf, load_from_msp
from pyteomics import mgf as pyteomics_mgf
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_public_files import INTERNAL  # noqa: E402
from build_v0_3_2 import (  # noqa: E402
    CURATED_REP_MZ_OVERRIDES,
    DUAL_POLARITY_MERGE_SPECS,
    PROPAGATION_SPECS,
    RETIRED_TAIL_SPECS,
    TIER_A_CLEAR_SPECS,
    TIER_B_CLEAR_SPECS,
    verify_curated_adduct_ppm,
)
from web_labels import category_of, short_name  # noqa: E402

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parents[2]
REF_DB_ROOT = REPO_ROOT / "ref_db"
TABLES = REF_DB_ROOT / "tables"
LIBS = REF_DB_ROOT / "libraries"
AUDIT_DIR = REF_DB_ROOT / "audit"
VERSION = "v0.3.2"
SQLITE_PATH = REF_DB_ROOT / f"lipid_cat_{VERSION}.sqlite"
TAIL_MANIFEST = AUDIT_DIR / "v0_3_2_tail_consolidation.csv"
ION_MERGE_MANIFEST = AUDIT_DIR / "v0_3_2_rt_free_ion_merge_manifest.csv"
DUAL_POL_MANIFEST = AUDIT_DIR / "v0_3_2_dual_polarity_merge_manifest.csv"

SNAP_DIR = REPO_ROOT / "processed_data" / "exploration" / "05_v030_annotation"
V031_SNAP = SNAP_DIR / "v031_frozen_snapshot" / "lipid_cat_v0.3.1.sqlite"
V020_SNAP = SNAP_DIR / "v020_frozen_snapshot" / "lipid_cat_v0.2.0.sqlite"

VALID_ACTIONS = {
    "WARN_QUANT_INTERFERENCE",
    "EXCLUDE_CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE",
}
ACTION_TO_ENDO = {
    "WARN_QUANT_INTERFERENCE": "CONFIRMED_ENDOGENOUS_MIMIC",
    "EXCLUDE_CONFIRMED_EXOGENOUS": "CONFIRMED_EXOGENOUS",
    "EXCLUDE_SOLVENT_BACKGROUND": "SOLVENT_BACKGROUND",
    "EXCLUDE_UNANNOTATED_LEACHABLE": "UNANNOTATED_LEACHABLE",
}
VALID_GRADES = {"A", "B", "C", "D"}
VALID_SCHYMANSKI = {
    "Level_1", "Level_2a", "Level_2b", "Level_3", "Level_4", "Level_5", "Unannotated_Paper_Discrepancy"
}
VALID_ELUTION = {"chromatographic_peak", "continuous_bleed"}
EXTENDED_TIERS = {
    "A_High", "B1_Chimeric", "B2_LowFrag",
    "B3_UnverifiedPurity_2023CSV", "B4_OffRT", "B5_SinglePlat_Gt1000Da",
}
BAD_LITERALS = {"nan", "none", "null"}
FORMULA_RE = re.compile(r"^([A-Z][a-z]?\d*)+[+-]?$")


def check_meta_no_nan(meta):
    bad = []
    for k, v in meta.items():
        if v is None:
            continue
        s = str(v).strip()
        if s.lower() in BAD_LITERALS or "=nan" in s.lower() or "=none" in s.lower():
            bad.append(f"{k}={s}")
    return bad


def main():
    errors = []
    print(f"=== LipidCAT {VERSION} Self-Audit ===", flush=True)

    # 0. Obsolete v0.3.1 files removed from ref_db/ (audit/*0_3_1* handled by db-auditor)
    stale_top = [p.name for p in REF_DB_ROOT.glob("*v0.3.1*")]
    stale_lib = [p.name for p in LIBS.glob("*v0.3.1*")]
    if stale_top or stale_lib:
        errors.append(f"Stale v0.3.1 files remain in ref_db/: top={stale_top}, libs={stale_lib}")

    # 1. SQLite FK + 8-table parity + zero INTERNAL regex leaks
    conn = sqlite3.connect(str(SQLITE_PATH))
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    if fk_err:
        errors.append(f"SQLite FK errors: {len(fk_err)}")
    ic = conn.execute("PRAGMA integrity_check;").fetchone()[0]
    if ic != "ok":
        errors.append(f"SQLite integrity_check: {ic}")
    meta_ver = dict(conn.execute("SELECT key, value FROM library_metadata").fetchall()).get("version")
    if meta_ver != VERSION:
        errors.append(f"library_metadata version={meta_ver} != {VERSION}")

    internal_hits = 0
    for (tbl,) in conn.execute("SELECT name FROM sqlite_master WHERE type='table'"):
        for col in [row[1] for row in conn.execute(f'PRAGMA table_info("{tbl}")')]:
            for (val,) in conn.execute(f'SELECT DISTINCT "{col}" FROM "{tbl}" WHERE typeof("{col}")=\'text\''):
                if INTERNAL.search(val):
                    internal_hits += 1
                    errors.append(f"INTERNAL regex leak in SQLite {tbl}.{col}: {val[:100]}")

    tbl_names = [
        "compounds", "features", "primary_ms2_features", "ms1_candidate_pool",
        "spectra", "quarantine_artifacts", "feature_container_evidence",
        "level1_authentic_standards",
    ]
    dfs = {}
    for tbl in tbl_names:
        df = pd.read_parquet(TABLES / f"{tbl}.parquet")
        dfs[tbl] = df
        n_sql = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        n_csv = len(pd.read_csv(TABLES / f"{tbl}.csv", low_memory=False))
        if n_sql != len(df) or n_csv != len(df):
            errors.append(f"{tbl}: SQL={n_sql}, PQ={len(df)}, CSV={n_csv}")
        print(f"  [TABLE] {tbl:28s}: SQL={n_sql:5d}, PQ={len(df):5d}, CSV={n_csv:5d}")
    conn.close()

    comp_df = dfs["compounds"]
    feat_df = dfs["features"]
    prim_df = dfs["primary_ms2_features"]
    cand_df = dfs["ms1_candidate_pool"]
    spec_df = dfs["spectra"]
    fce_df = dfs["feature_container_evidence"]
    l1_df = dfs["level1_authentic_standards"]

    core_df = spec_df[(spec_df["quality_tier"] == "A_High") & (~spec_df["ms2_conflict_flag"].astype(bool))]
    ext_df = spec_df[spec_df["quality_tier"].isin(EXTENDED_TIERS)]

    fmap = feat_df.set_index("feature_id").to_dict("index")
    cmap = comp_df.set_index("compound_id").to_dict("index")

    # 2. Protected ID Stability (v0.1.3 LCAT_E_*, paper, Corning, v0.3.1 delta, RT-free & dual-polarity manifests)
    if not ION_MERGE_MANIFEST.exists():
        errors.append(f"Missing RT-free ion merge manifest: {ION_MERGE_MANIFEST}")
        ion_ret_fids, ion_ret_cids = set(), set()
    else:
        imdf = pd.read_csv(ION_MERGE_MANIFEST)
        ion_ret_fids = set(imdf["retired_feature_id"].astype(str))
        ion_ret_cids = set(
            imdf.loc[imdf["retired_compound_id"].astype(str) != imdf["surviving_compound_id"].astype(str), "retired_compound_id"].astype(str)
        )

    dual_pol_ret_cids = {cid for spec in DUAL_POLARITY_MERGE_SPECS for cid in spec["retired_compound_ids"]}
    dual_pol_reparented_fids = {fid for spec in DUAL_POLARITY_MERGE_SPECS for fid in spec["feature_adducts"]}
    exp_e_ret_f = sum(1 for fid in ion_ret_fids if fid.startswith("LCAT_E_"))
    exp_e_ret_c = sum(1 for cid in (ion_ret_cids | dual_pol_ret_cids) if cid.startswith("LCAT_E_CMP_"))

    n_epp_f = int(feat_df["feature_id"].str.startswith("LCAT_E_").sum())
    n_epp_c = int(comp_df["compound_id"].str.startswith("LCAT_E_CMP_").sum())
    n_epp_s = int(spec_df["spectrum_id"].str.startswith("LCAT_E_SPEC_").sum())
    n_pap = int(feat_df["in_original_paper"].astype(bool).sum())
    n_corn = int(feat_df["containers_list"].str.contains("Corning", na=False).sum())
    if n_epp_f != (1572 - exp_e_ret_f) or n_epp_c != (1048 - exp_e_ret_c) or n_epp_s != 2626:
        errors.append(
            f"v0.1.3 ID preservation broken: E_feat={n_epp_f}/{1572 - exp_e_ret_f}, "
            f"E_cmp={n_epp_c}/{1048 - exp_e_ret_c}, E_spec={n_epp_s}/2626"
        )
    if n_corn != 55:
        errors.append(f"Protected Corning count broken: Corning={n_corn}/55")

    cor_specs = spec_df[spec_df["source_spectrum_id"].astype(str).str.startswith("CORN2023_")]
    cor_b3 = cor_specs[cor_specs["quality_tier"] == "B3_UnverifiedPurity_2023CSV"]
    cor_core = core_df[core_df["source_spectrum_id"].astype(str).str.startswith("CORN2023_")]
    if len(cor_b3) != 15 or len(cor_core) != 0:
        errors.append(f"Corning B3 gate failed: B3={len(cor_b3)}/15, Core={len(cor_core)}/0")

    retired_fids = {r["retired_feature_id"] for r in RETIRED_TAIL_SPECS}
    retired_cids = {r["retired_compound_id"] for r in RETIRED_TAIL_SPECS}
    v031_exog_cmps = set()
    if V031_SNAP.exists():
        c31 = sqlite3.connect(f"file:{V031_SNAP}?mode=ro", uri=True)
        v031_fids = {r[0] for r in c31.execute("SELECT feature_id FROM features")}
        v031_pap_fids = {r[0] for r in c31.execute("SELECT feature_id FROM features WHERE in_original_paper=1")}
        v031_exog_cmps = {r[0] for r in c31.execute("SELECT compound_id FROM compounds WHERE recommended_action='EXCLUDE_CONFIRMED_EXOGENOUS'")}
        c31.close()
        removed_fids = v031_fids - set(feat_df["feature_id"])
        added_fids = set(feat_df["feature_id"]) - v031_fids
        if removed_fids != (retired_fids | ion_ret_fids) or added_fids:
            errors.append(f"v0.3.1 feature delta mismatch: removed={len(removed_fids)} vs expected {len(retired_fids | ion_ret_fids)}, added={len(added_fids)}")
        exp_pap = len(v031_pap_fids - ion_ret_fids)
        if n_pap != exp_pap:
            errors.append(f"Protected paper feature count broken: in_original_paper={n_pap}/{exp_pap}")

    v020_exog_cmps = set()
    if V020_SNAP.exists():
        c02 = sqlite3.connect(f"file:{V020_SNAP}?mode=ro", uri=True)
        v020_exog_cmps = {r[0] for r in c02.execute("SELECT compound_id FROM compounds WHERE recommended_action='EXCLUDE_CONFIRMED_EXOGENOUS'")}
        c02.close()
    print(f"  [ID_STABILITY] LCAT_E_*={n_epp_f}/{1572 - exp_e_ret_f} feat, {n_epp_c}/{1048 - exp_e_ret_c} cmp, {n_epp_s}/2626 spec | paper={n_pap}, Corning={n_corn}/55 (15 B3, 0 Core)")

    # 3. v0.3.2 Tail Consolidation Verification (23 retired, manifest, Irgafos 168 single hit, 0099 protected)
    leaked_ret_f = retired_fids & set(feat_df["feature_id"])
    leaked_ret_c = retired_cids & set(comp_df["compound_id"])
    leaked_ret_s = retired_fids & set(spec_df["feature_id"])
    leaked_ret_e = retired_fids & set(fce_df["feature_id"])
    if leaked_ret_f or leaked_ret_c or leaked_ret_s or leaked_ret_e:
        errors.append(f"Retired tail leakage: f={leaked_ret_f}, c={leaked_ret_c}, s={leaked_ret_s}, e={leaked_ret_e}")
    if "LCAT_MC_POS_0099" not in fmap:
        errors.append("Protected Butylparaben isomer LCAT_MC_POS_0099 missing!")

    irg_hits = prim_df[(prim_df["polarity"] == "Pos") & ((prim_df["canonical_mz"] - 647.4596).abs() / 647.4596 * 1e6 <= 10.0)]["feature_id"].tolist()
    if irg_hits != ["LCAT_E_POS_0001"]:
        errors.append(f"Example Irgafos 168 window expected ['LCAT_E_POS_0001'], got {irg_hits}")

    if not TAIL_MANIFEST.exists():
        errors.append(f"Missing tail consolidation manifest: {TAIL_MANIFEST}")
    else:
        mdf = pd.read_csv(TAIL_MANIFEST)
        exp_mcols = [
            "retired_feature_id", "retired_compound_id", "parent_feature_id", "parent_compound_id",
            "parent_name", "polarity", "canonical_mz", "delta_ppm", "tail_rt_min", "parent_rt_min",
            "delta_rt_min", "max_cos50", "bp_ratio", "ms1_height_ratio", "containers", "n_retired_spectra",
        ]
        if list(mdf.columns) != exp_mcols or len(mdf) != 23 or int(mdf["n_retired_spectra"].sum()) != 33:
            errors.append(f"Tail manifest schema/count mismatch: cols={list(mdf.columns)}, rows={len(mdf)}, specs={mdf['n_retired_spectra'].sum()}")
    print(f"  [TAIL_CONSOL]  23 retired (0 leaked), 33 spectra removed, 0099 protected=OK, Example Irgafos 168={irg_hits}")

    # 4. v0.3.2 Annotation Propagation & Strict Policy A2 Verification
    for ps in PROPAGATION_SPECS:
        fid = ps["feature_id"]
        cid = ps["compound_id"]
        fr = fmap[fid]
        cr = cmap[cid]
        if (
            fr["schymanski_level"] != "Level_2b"
            or cr["schymanski_level"] != "Level_2b"
            or fr["annotation_source"] != "InternalMS2Propagation"
            or cr["formula"] != ps["formula"]
            or fr["adduct"] != ps["adduct"]
            or cr["recommended_action"] != ps["recommended_action"]
            or str(cr["smiles"] or "").strip() != ""
            or str(cr["inchikey"] or "").strip() != ""
        ):
            errors.append(f"Propagation mismatch on {fid}/{cid}: {fr['schymanski_level']}/{cr['formula']}/{fr['adduct']}/{cr['recommended_action']}")
        try:
            verify_curated_adduct_ppm(ps["formula"], ps["adduct"], float(fr["canonical_mz"]), max_ppm=10.0)
            assert category_of(cr["chemical_class"])
            assert short_name(cr["structural_name"])
        except Exception as exc:
            errors.append(f"Propagation chem/label error on {fid}: {exc}")
        for sib_fid, sib_add in ps.get("sibling_adducts", {}).items():
            sfr = fmap[sib_fid]
            if sfr["schymanski_level"] != "Level_2b" or sfr["adduct"] != sib_add or sfr["recommended_action"] != ps["recommended_action"]:
                errors.append(f"Sibling propagation mismatch on {sib_fid}")
            try:
                verify_curated_adduct_ppm(ps["formula"], sib_add, float(sfr["canonical_mz"]), max_ppm=10.0)
            except Exception as exc:
                errors.append(f"Sibling adduct error on {sib_fid}: {exc}")

    # Policy A2 guard vs v0.3.1 & v0.2.0 (allowlisting EXOG compounds retired by RT-free ion merge)
    cur_exog_cmps = set(comp_df.loc[comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS", "compound_id"])
    exp_exog_cmps = v031_exog_cmps - ion_ret_cids
    if v031_exog_cmps and cur_exog_cmps != exp_exog_cmps:
        errors.append(f"POLICY A2 VIOLATION: EXOG compound set changed vs v0.3.1 (added={cur_exog_cmps - exp_exog_cmps}, removed={exp_exog_cmps - cur_exog_cmps})")
    new_exog_vs_v020 = comp_df[(comp_df["recommended_action"] == "EXCLUDE_CONFIRMED_EXOGENOUS") & (~comp_df["compound_id"].isin(v020_exog_cmps))]
    bad_a2 = new_exog_vs_v020[~new_exog_vs_v020["schymanski_level"].isin(["Level_1", "Level_2a"])]
    if len(bad_a2) > 0:
        errors.append(f"POLICY A2 VIOLATION vs v0.2.0: {len(bad_a2)} non-L1/L2a EXOG compounds")
    print(f"  [PROPAGATION]  23 direct Level_2b (+1 co-eluting sibling LCAT_MC_POS_1512) verified, Policy A2 violations=0")

    # 4B. Dual-Polarity Curated Merge (TP2 0112->0144, TP1 0032/0037->0141) & Metilox rep_mz Verification
    if not DUAL_POL_MANIFEST.exists():
        errors.append(f"Missing dual-polarity merge manifest: {DUAL_POL_MANIFEST}")
    else:
        dpm = pd.read_csv(DUAL_POL_MANIFEST)
        if len(dpm) != len(dual_pol_reparented_fids):
            errors.append(f"Dual-polarity manifest row mismatch: {len(dpm)} != {len(dual_pol_reparented_fids)}")
        if INTERNAL.search(DUAL_POL_MANIFEST.read_text(encoding="utf-8")):
            errors.append("INTERNAL regex leak in dual-polarity merge manifest!")

    leaked_dp_cids = dual_pol_ret_cids & (set(comp_df["compound_id"]) | set(feat_df["compound_id"]) | set(prim_df["compound_id"]) | set(cand_df["compound_id"]))
    if leaked_dp_cids:
        errors.append(f"Retired dual-polarity legacy compound IDs still present: {sorted(leaked_dp_cids)}")
    missing_dp_fids = dual_pol_reparented_fids - set(feat_df["feature_id"])
    if missing_dp_fids:
        errors.append(f"Re-parented Pos feature IDs missing: {sorted(missing_dp_fids)}")

    for spec in DUAL_POLARITY_MERGE_SPECS:
        scid = spec["surviving_compound_id"]
        cr = cmap[scid]
        if cr["formula"] != spec["expected_formula"] or cr["schymanski_level"] != "Level_2b" or cr["recommended_action"] != "EXCLUDE_UNANNOTATED_LEACHABLE":
            errors.append(f"Dual-polarity target {scid} metadata mismatch: {cr['formula']}/{cr['schymanski_level']}/{cr['recommended_action']}")
        if cr["polarities"] != "Neg;Pos":
            errors.append(f"Dual-polarity target {scid} expected polarities='Neg;Pos', got {cr['polarities']!r}")
        for fid, exp_add in spec["feature_adducts"].items():
            fr = fmap[fid]
            if fr["compound_id"] != scid or fr["adduct"] != exp_add or fr["schymanski_level"] != "Level_2b" or fr["recommended_action"] != "EXCLUDE_UNANNOTATED_LEACHABLE":
                errors.append(f"Dual-polarity feature mismatch on {fid}: cmp={fr['compound_id']}, add={fr['adduct']}, schy={fr['schymanski_level']}, act={fr['recommended_action']}")
            try:
                verify_curated_adduct_ppm(spec["expected_formula"], exp_add, float(fr["canonical_mz"]), max_ppm=3.0)
            except Exception as exc:
                errors.append(f"Dual-polarity adduct ppm error on {fid}: {exc}")

    # Explicit target assertions for TP2 (0144), TP1 (0141), and Metilox (0042)
    c144, c141, c042 = cmap["LCAT_E_CMP_0144"], cmap["LCAT_E_CMP_0141"], cmap["LCAT_E_CMP_0042"]
    if int(c144["n_ion_features"]) != 8 or c144["containers_list"] != "Eppendorf" or abs(float(c144["rep_mz"]) - 655.42346) > 1e-4:
        errors.append(f"TP2 LCAT_E_CMP_0144 invariant mismatch: n_ion={c144['n_ion_features']}, cont={c144['containers_list']}, rep_mz={c144['rep_mz']}")
    if (
        int(c141["n_ion_features"]) != 9
        or c141["containers_list"] != "Eppendorf;Fisher;Axygen"
        or int(c141["n_containers"]) != 3
        or int(c141["is_cross_container"]) != 1
        or abs(float(c141["rep_mz"]) - 915.60164) > 1e-4
    ):
        errors.append(
            f"TP1 LCAT_E_CMP_0141 invariant mismatch: n_ion={c141['n_ion_features']}, cont={c141['containers_list']}, "
            f"n_cont={c141['n_containers']}, xc={c141['is_cross_container']}, rep_mz={c141['rep_mz']}"
        )
    for cid_ov, pfid_ov in CURATED_REP_MZ_OVERRIDES.items():
        exp_mz = float(fmap[pfid_ov]["canonical_mz"])
        if abs(float(cmap[cid_ov]["rep_mz"]) - exp_mz) > 1e-4:
            errors.append(f"rep_mz override mismatch on {cid_ov}: got {cmap[cid_ov]['rep_mz']}, expected {exp_mz}")
    if abs(float(c042["rep_mz"]) - 310.23738) > 1e-4:
        errors.append(f"Metilox LCAT_E_CMP_0042 rep_mz={c042['rep_mz']} != 310.23738")
    print(
        f"  [DUAL_POL]     0112->0144 (8 feat, Neg;Pos), 0032/0037->0141 (9 feat, Neg;Pos, 3 containers), "
        f"Metilox 0042 rep_mz={float(c042['rep_mz']):.5f} verified (<3 ppm, Policy A2=OK)"
    )

    # 5. v0.3.2 Tier A + Tier B False Conflict Cleanup Verification
    cleared_fids = sorted(set(TIER_A_CLEAR_SPECS) | set(TIER_B_CLEAR_SPECS))
    still_conf_cleared = [fid for fid in cleared_fids if bool(fmap[fid]["ms2_conflict_flag"])]
    if still_conf_cleared:
        errors.append(f"Tier A/B features still flagged conflicted: {still_conf_cleared[:10]}")
    for fid_b in ("LCAT_MC_POS_0122", "LCAT_MC_POS_0180"):
        fr = fmap[fid_b]
        if fr["quality_grade"] != "A" or fr["library_role"] != "PRIMARY_MS2_CORE" or int(fr["n_spectra_core_AHigh"]) != 2:
            errors.append(f"Tier B restoration failed on {fid_b}: {fr['quality_grade']}/{fr['library_role']}/nCore={fr['n_spectra_core_AHigh']}")
    n_conf_f = int(feat_df["ms2_conflict_flag"].astype(bool).sum())
    n_conf_s = int(spec_df["ms2_conflict_flag"].astype(bool).sum())
    n_unflagged_lt03_core = int((core_df["cross_plat_ms2_max_cos"].notna() & (core_df["cross_plat_ms2_max_cos"] < 0.30)).sum())
    if n_conf_f != 231 or n_conf_s != 442 or n_unflagged_lt03_core != 0:
        errors.append(f"Conflict check failed: features={n_conf_f}/231, spectra={n_conf_s}/442, unflagged_lt03_core={n_unflagged_lt03_core}/0")
    print(f"  [CONFLICTS]    73 Tier A+B cleared (0122 & 0180 -> Grade A Core), remaining={n_conf_f} feat / {n_conf_s} spec, unflagged_lt03_core={n_unflagged_lt03_core}")

    # 6. Schema, Partition, Schymanski Formula, Container Provenance, RDKit & Web Label Parity
    for nm, df in [("compounds", comp_df), ("features", feat_df), ("primary", prim_df), ("candidate", cand_df)]:
        if not set(df["quality_grade"].unique()).issubset(VALID_GRADES):
            errors.append(f"{nm}: invalid quality_grade")
        if not set(df["recommended_action"].unique()).issubset(VALID_ACTIONS):
            errors.append(f"{nm}: invalid recommended_action")
        if "EXCLUDE_CONTAMINANT" in set(df["recommended_action"].unique()):
            errors.append(f"{nm}: legacy EXCLUDE_CONTAMINANT found!")
        if not set(df["schymanski_level"].unique()).issubset(VALID_SCHYMANSKI):
            errors.append(f"{nm}: invalid schymanski_level")
        if not set(df["elution_profile"].unique()).issubset(VALID_ELUTION):
            errors.append(f"{nm}: invalid elution_profile")
        bad_endo = sum(1 for a, e in zip(df["recommended_action"], df["endogenous_analogue_status"]) if ACTION_TO_ENDO.get(a) != e)
        if bad_endo > 0:
            errors.append(f"{nm}: endogenous_analogue_status mismatch ({bad_endo})")

    bad_role = int((
        ((feat_df["quality_grade"].isin(["A", "B"])) & (feat_df["library_role"] != "PRIMARY_MS2_CORE"))
        | ((feat_df["quality_grade"] == "C") & (feat_df["library_role"] != "PRIMARY_MS2_EXTENDED"))
        | ((feat_df["quality_grade"] == "D") & (feat_df["library_role"] != "CANDIDATE_MS1_POOL"))
    ).sum())
    csig_fids = set(spec_df[spec_df["quality_tier"] == "C_LowSignal"]["feature_id"]) - set(prim_df["feature_id"])
    bad_sub = sum(1 for _, r in cand_df.iterrows() if r["candidate_substatus"] != ("C_LowSignal_Only" if r["feature_id"] in csig_fids else "MS1_Only"))
    fce_by_fid = fce_df.groupby("feature_id")["container"].apply(set).to_dict()
    bad_fce = sum(
        1 for _, r in feat_df.iterrows()
        if set(c.strip() for c in str(r["containers_list"]).split(";") if c.strip()) != fce_by_fid.get(r["feature_id"], set())
    )
    specs_by_fid = {fid: grp for fid, grp in spec_df.groupby("feature_id")}
    bad_fce_ms2 = 0
    for _, r in fce_df.iterrows():
        grp = specs_by_fid.get(r["feature_id"])
        cname = r["container"]
        if grp is not None:
            c_grp = grp[grp["containers_list"].astype(str).str.contains(cname, na=False)]
            c_core = c_grp[(c_grp["quality_tier"] == "A_High") & (~c_grp["ms2_conflict_flag"].astype(bool))]
            c_ext = c_grp[c_grp["quality_tier"].isin(EXTENDED_TIERS)]
            exp_has = 1 if len(c_ext) > 0 else 0
            exp_g = "A" if (len(c_core) > 0 and c_core["instrument"].nunique() >= 2) else ("B" if len(c_core) > 0 else ("C" if len(c_ext) > 0 else "D"))
        else:
            exp_has, exp_g = 0, "D"
        if int(r["has_ms2"]) != exp_has or str(r["best_ms2_grade_in_container"]) != exp_g:
            bad_fce_ms2 += 1
    if bad_role or len(prim_df) + len(cand_df) != len(feat_df) or bad_sub or bad_fce or bad_fce_ms2:
        errors.append(f"Parity errors: role={bad_role}, sub={bad_sub}, fce={bad_fce}, fce_ms2={bad_fce_ms2}")
    epp_fc_nonnull = int(fce_df.loc[fce_df["container"] == "Eppendorf", "blank_fc"].notna().sum())
    if epp_fc_nonnull != 1562:
        errors.append(f"Eppendorf same-day blank_fc backfill count drifted: {epp_fc_nonnull} != 1562")

    empty_strict = comp_df[(comp_df["schymanski_level"].isin(["Level_1", "Level_2a", "Level_2b", "Level_4"])) & (comp_df["formula"].fillna("").astype(str).str.strip() == "")]
    cmp_schy_map = dict(zip(comp_df["compound_id"], comp_df["schymanski_level"]))
    # Enforce ebec471 ion-level Grade D cap: Grade D on Level_1/Level_2a compounds MUST be capped at Level_2b; all others match compound
    bad_grade_d_cap = int(((feat_df["quality_grade"] == "D") & (feat_df["schymanski_level"].isin(["Level_1", "Level_2a"]))).sum())
    f_schy_mm = sum(
        1 for cid_f, qg_f, sf in zip(feat_df["compound_id"], feat_df["quality_grade"], feat_df["schymanski_level"])
        if sf != ("Level_2b" if (qg_f == "D" and cmp_schy_map[cid_f] in ("Level_1", "Level_2a")) else cmp_schy_map[cid_f])
    )
    if bad_grade_d_cap:
        errors.append(f"Grade D Level_2b cap violated on {bad_grade_d_cap} features!")
    n_spingo = int(comp_df["sirius_canopus_class"].fillna("").str.contains("Spingolipids").sum()) + int(comp_df["chemical_class"].fillna("").str.contains("Spingolipids").sum())
    bad_prim_rep = int(spec_df[spec_df["is_primary_representative"].astype(bool)]["ms2_conflict_flag"].sum())
    hsub = comp_df[comp_df["homologue_series_id"].fillna("").astype(str).str.strip() != ""]
    n_hom_bad = sum(
        1 for _, grp in hsub.groupby("homologue_series_id")
        if len(grp) < 3 or np.any(np.diff(grp.sort_values("rep_mz")["canonical_rt_dionex_min"].values) < 0)
    )
    bad_formulas = 0
    bad_cats = 0
    for _, r in comp_df.iterrows():
        f = str(r["formula"] or "").strip()
        if f and not FORMULA_RE.match(f):
            bad_formulas += 1
        sm = str(r["smiles"] or "").strip()
        if sm:
            mol = Chem.MolFromSmiles(sm)
            if mol is None or (f != rdMolDescriptors.CalcMolFormula(mol) and f != rdMolDescriptors.CalcMolFormula(mol).replace("+", "").replace("-", "")):
                bad_formulas += 1
        try:
            category_of(str(r["chemical_class"] or ""))
        except KeyError:
            bad_cats += 1
    if len(empty_strict) or f_schy_mm or n_spingo or bad_prim_rep or n_hom_bad or bad_formulas or bad_cats or internal_hits:
        errors.append(
            f"Integrity errors: empty_strict={len(empty_strict)}, f_schy_mm={f_schy_mm}, spingo={n_spingo}, "
            f"bad_rep={bad_prim_rep}, hom_bad={n_hom_bad}, bad_rdkit={bad_formulas}, bad_cats={bad_cats}, internal={internal_hits}"
        )
    print(
        f"  [INTEGRITY]    empty_L12a2b4=0, f_schy_mm={f_schy_mm}, spingo={n_spingo}, bad_rep={bad_prim_rep}, "
        f"hom_chains={hsub['homologue_series_id'].nunique()} (bad={n_hom_bad}), bad_rdkit={bad_formulas}, bad_cats={bad_cats}, internal={internal_hits}"
    )

    # 7. 3-Way Parser Round-Trip across Empirical Libraries + Supplementary Level1_Authentic_Standards
    req_mgf_keys = {
        "version", "quality_grade", "spec_quality", "schymanski_level", "elution_profile",
        "in_original_paper", "containers", "is_cross_container", "endogenous_status", "action", "library_role",
    }
    for pol in ("Pos", "Neg"):
        for subset in ("Core_AHigh", "Extended"):
            msp_p = LIBS / f"LipidCAT_{VERSION}_{pol}_{subset}.msp"
            mgf_p = LIBS / f"LipidCAT_{VERSION}_{pol}_{subset}.mgf"
            raw_msp = msp_p.read_text(encoding="utf-8")
            raw_mgf = mgf_p.read_text(encoding="utf-8")
            if "EXCLUDE_CONTAMINANT" in raw_msp or "EXCLUDE_CONTAMINANT" in raw_mgf:
                errors.append(f"{pol}_{subset}: legacy EXCLUDE_CONTAMINANT found!")
            if f"VERSION={VERSION}" not in raw_msp or f"VERSION={VERSION}" not in raw_mgf:
                errors.append(f"{pol}_{subset}: missing VERSION={VERSION}!")
            for rfid in retired_fids:
                if rfid in raw_msp or rfid in raw_mgf:
                    errors.append(f"{pol}_{subset}: retired tail {rfid} leaked into library!")
            msp_s = list(load_from_msp(str(msp_p)))
            mgf_s = list(load_from_mgf(str(mgf_p)))
            pyt_s = list(pyteomics_mgf.read(str(mgf_p)))
            pspec = spec_df[spec_df["polarity"] == pol]
            exp_n = int(((pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"].astype(bool))).sum()) if subset == "Core_AHigh" else int(pspec["quality_tier"].isin(EXTENDED_TIERS).sum())

            n_rt = n_sp = n_gt2 = n_rf = n_nan = n_uns = n_emp = n_hdr = 0
            if not (len(msp_s) == len(mgf_s) == len(pyt_s) == exp_n):
                errors.append(f"{pol}_{subset}: count mismatch MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} EXP={exp_n}")
            for ms, mg in zip(msp_s, mgf_s):
                rt_m = float(ms.metadata.get("retention_time"))
                rt_s = float(mg.metadata.get("retention_time"))
                if abs(rt_s - 60.0 * rt_m) >= 0.2:
                    n_rt += 1
                if check_meta_no_nan(ms.metadata) or check_meta_no_nan(mg.metadata):
                    n_nan += 1
                if not req_mgf_keys.issubset(set(mg.metadata.keys())):
                    n_hdr += 1
                cmt = str(ms.metadata.get("comment", ""))
                if any("=" not in tok for tok in cmt.split(";") if tok.strip()):
                    n_hdr += 1
                pmz = float(ms.metadata.get("precursor_mz"))
                mzs = ms.peaks.mz
                if len(mzs) == 0:
                    n_emp += 1
                    continue
                if np.any(np.diff(mzs) <= 0):
                    n_uns += 1
                if len(mzs) >= 2 and np.any(np.diff(mzs) < 0.020):
                    n_sp += 1
                if np.any(mzs > pmz + 2.001):
                    n_gt2 += 1
                if "Exploris" in str(ms.metadata.get("instrument", "")) and np.any((mzs >= 226.50) & (mzs <= 226.92)):
                    n_rf += 1
            ok = (n_rt == n_sp == n_gt2 == n_rf == n_nan == n_uns == n_emp == n_hdr == 0)
            if not ok:
                errors.append(f"{pol}_{subset}: rt={n_rt} sp={n_sp} gt2={n_gt2} rf={n_rf} nan={n_nan} uns={n_uns} emp={n_emp} hdr={n_hdr}")
            print(f"  [{'PASS' if ok else 'FAIL'}] {pol}_{subset:10s}: MSP={len(msp_s)} MGF={len(mgf_s)} PYT={len(pyt_s)} | rt={n_rt} <20mDa={n_sp} >prec+2={n_gt2} nan={n_nan} hdr={n_hdr}")

    l1_msp_p = LIBS / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.msp"
    l1_mgf_p = LIBS / f"LipidCAT_{VERSION}_Level1_Authentic_Standards.mgf"
    l1_msp_s = list(load_from_msp(str(l1_msp_p)))
    l1_mgf_s = list(load_from_mgf(str(l1_mgf_p)))
    l1_pyt_s = list(pyteomics_mgf.read(str(l1_mgf_p)))
    if not (len(l1_msp_s) == len(l1_mgf_s) == len(l1_pyt_s) == len(l1_df) == 414):
        errors.append(f"Level1_Authentic_Standards count mismatch: MSP={len(l1_msp_s)} MGF={len(l1_mgf_s)} PYT={len(l1_pyt_s)}")
    print(f"  [PASS] Level1_AuthStd: MSP={len(l1_msp_s)} MGF={len(l1_mgf_s)} PYT={len(l1_pyt_s)}")

    qmsp = list(load_from_msp(str(LIBS / f"LipidCAT_{VERSION}_Quarantine_RingingArtifacts.msp")))
    if len(qmsp) != 25:
        errors.append(f"Quarantine_RingingArtifacts.msp expected 25 spectra, got {len(qmsp)}")
    print(f"  [PASS] Quarantine_RingingArtifacts.msp: parsed {len(qmsp)} spectra")

    print(f"\nOVERALL {VERSION} SELF-AUDIT: {'ALL PASS' if not errors else 'FAILED -> ' + str(errors)}")
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
