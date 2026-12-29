"""
LEGACY HISTORICAL PATCH SCRIPT (v0.1.0 -> v0.1.1, 2026-12-16).
Superseded by the reproducible end-to-end builder `build_v0_1_3.py` (archived for provenance;
frozen v0.1.2 baseline is preserved in Git commit history).
"""
import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os
import re
import json
import time
import shutil
import sqlite3
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

V010_ROOT = str(_REPO_ROOT / "ref_db/v0.1.0")
V011_ROOT = str(_REPO_ROOT / "ref_db/v0.1.1")
V011_TABLES = os.path.join(V011_ROOT, "tables")
V011_LIBS = os.path.join(V011_ROOT, "libraries")
V011_SQLITE = os.path.join(V011_ROOT, "lipid_cat_v0.1.1.sqlite")

os.makedirs(V011_TABLES, exist_ok=True)
os.makedirs(V011_LIBS, exist_ok=True)

TIER_RANK = {"A_High": 4, "B1_Chimeric": 3, "B2_LowFrag": 2, "C_LowSignal": 1}
CE40_SET = {"CID40", "sHCD35-40-45", "sHCD30-40-50"}


def clean_str(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return ""
    s = str(val).strip()
    if s.lower() in ("nan", "none", "null", "na", "n/a"):
        return ""
    return re.sub(r"\s+", " ", s)


def cosine_ge85_noprec(p1, p2, prec_mz, tol=0.02):
    def prep(pts):
        if not pts:
            return np.zeros((0, 2), dtype=np.float64)
        a = np.array(pts, dtype=np.float64)
        d = a[:, 0] - prec_mz
        m = (a[:, 0] >= 85.0) & ((d < -0.5) | (d > 2.5))
        a = a[m]
        if len(a) == 0:
            return a
        a[:, 1] = a[:, 1] / a[:, 1].max() * 100.0
        return a

    a, b = prep(p1), prep(p2)
    na, nb = len(a), len(b)
    if na == 0 or nb == 0:
        return np.nan, na, nb
    pairs = []
    for i in range(na):
        for j in range(nb):
            if abs(a[i, 0] - b[j, 0]) <= tol:
                pairs.append((float(a[i, 1] * b[j, 1]), i, j))
    if not pairs:
        return 0.0, na, nb
    pairs.sort(reverse=True)
    ua, ub, dot = set(), set(), 0.0
    for prod, i, j in pairs:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            dot += prod
    denom = float(np.linalg.norm(a[:, 1]) * np.linalg.norm(b[:, 1]))
    return (dot / denom if denom > 0 else 0.0), na, nb


def write_standard_msp_and_mgf_v011(spec_df, feat_map, comp_map, msp_path, mgf_path, polarity):
    """
    Export v0.1.1 MSP & MGF using features.canonical_mz for PRECURSORMZ / PEPMASS (Fix #2),
    while preserving raw obs_prec_mz and prec_offset_ppm in COMMENT / MGF metadata.
    MSP RETENTIONTIME in minutes; MGF RTINSECONDS = 60 * RETENTIONTIME in seconds.
    """
    n_written = 0
    with open(msp_path, "w", encoding="utf-8") as fmsp, open(mgf_path, "w", encoding="utf-8") as fmgf:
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
            off_ppm = float(s["prec_offset_ppm"])
            rt_min = float(f["canonical_rt_dionex_min"])
            rt_sec = round(rt_min * 60.0, 2)
            charge = int(f["charge"]) if pd.notna(f["charge"]) and int(f["charge"]) > 0 else 1
            adduct = clean_str(f["adduct"]) or ("[M+H]+" if polarity == "Positive" else "[M-H]-")
            sname = clean_str(c["structural_name"])
            title_core = f"{s['spectrum_id']} | {fid}" + (f" | {sname}" if sname else "")
            title_core = re.sub(r"[\r\n]+", " ", title_core).strip()

            formula = clean_str(c["formula"])
            smiles = clean_str(c["smiles"])
            inchikey = clean_str(c["inchikey"])
            paper_id = clean_str(f["paper_id"])
            action = clean_str(f["recommended_action"]) or "EXCLUDE_CONTAMINANT"
            mimic = "True" if bool(f["is_endogenous_lipid_mimic"]) else "False"
            tier = clean_str(s["quality_tier"])
            inst = clean_str(s["instrument"])
            inst_type = clean_str(s["analyzer_type"])
            ce = clean_str(s["collision_energy"])
            acq = clean_str(s["acq_mode"])

            comm_parts = [
                f"LCAT_SPEC={s['spectrum_id']}",
                f"LCAT_FEAT={fid}",
                f"LCAT_CMP={cid}",
                f"VERSION=v0.1.1",
                f"QUALITY={tier}",
                f"ACTION={action}",
                f"ENDOGENOUS_MIMIC={mimic}",
                f"ACQ_MODE={acq}",
                f"CONFIDENCE={f['confidence_tier']}",
                f"N_PLATFORMS={int(f['n_platforms_detected'])}",
                f"OBS_PRECURSORMZ={obs_mz:.5f}",
                f"PREC_OFFSET_PPM={off_ppm:+.2f}",
            ]
            if paper_id:
                comm_parts.append(f"PAPER_ID={paper_id}")
            if pd.notna(s["precursor_purity"]):
                comm_parts.append(f"PURITY={float(s['precursor_purity']):.3f}")
            if pd.notna(s["ms2_snr"]):
                comm_parts.append(f"SNR={float(s['ms2_snr']):.1f}")
            if pd.notna(s["cross_plat_ms2_max_cos"]):
                comm_parts.append(f"XPLAT_COS={float(s['cross_plat_ms2_max_cos']):.3f}")
            if pd.notna(f["rt_bruker_min"]):
                comm_parts.append(f"RT_BRUKER={float(f['rt_bruker_min']):.3f}")
            if pd.notna(f["rt_qehf_min"]):
                comm_parts.append(f"RT_QEHF={float(f['rt_qehf_min']):.3f}")
            if pd.notna(f["rt_agilent_min"]):
                comm_parts.append(f"RT_AGILENT={float(f['rt_agilent_min']):.3f}")
            if pd.notna(f["rt_exploris_min"]):
                comm_parts.append(f"RT_EXPLORIS={float(f['rt_exploris_min']):.3f}")
            if clean_str(c["homologue_series_id"]):
                comm_parts.append(f"HOMOLOGUE={clean_str(c['homologue_series_id'])}")
            if bool(f.get("solvent_overlap_flag", False)):
                comm_parts.append("SOLVENT_OVERLAP=True")
            if bool(s.get("ms2_conflict_flag", False)):
                comm_parts.append("MS2_CONFLICT=True")
            comment_str = ";".join(comm_parts)

            # ---- MSP ----
            fmsp.write(f"NAME: {title_core}\n")
            fmsp.write(f"PRECURSORMZ: {canon_mz:.5f}\n")
            fmsp.write(f"PRECURSORTYPE: {adduct}\n")
            fmsp.write(f"RETENTIONTIME: {rt_min:.3f}\n")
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

            # ---- MGF ----
            ch_sign = "+" if polarity == "Positive" else "-"
            fmgf.write("BEGIN IONS\n")
            fmgf.write(f"TITLE={title_core}\n")
            fmgf.write(f"PEPMASS={canon_mz:.5f}\n")
            fmgf.write(f"CHARGE={charge}{ch_sign}\n")
            fmgf.write(f"RTINSECONDS={rt_sec:.2f}\n")
            fmgf.write(f"IONMODE={polarity}\n")
            fmgf.write(f"ADDUCT={adduct}\n")
            fmgf.write(f"SPECTRUMID={s['spectrum_id']}\n")
            fmgf.write(f"FEATURE_ID={fid}\n")
            fmgf.write(f"COMPOUND_ID={cid}\n")
            fmgf.write(f"INSTRUMENTTYPE={inst_type}\n")
            fmgf.write(f"INSTRUMENT={inst}\n")
            fmgf.write(f"COLLISION_ENERGY={ce}\n")
            fmgf.write(f"QUALITY={tier}\n")
            fmgf.write(f"ACTION={action}\n")
            fmgf.write(f"ENDOGENOUS_MIMIC={mimic}\n")
            fmgf.write(f"OBS_PRECURSORMZ={obs_mz:.5f}\n")
            fmgf.write(f"PREC_OFFSET_PPM={off_ppm:+.2f}\n")
            if formula:
                fmgf.write(f"FORMULA={formula}\n")
            if smiles:
                fmgf.write(f"SMILES={smiles}\n")
            if inchikey:
                fmgf.write(f"INCHIKEY={inchikey}\n")
            if paper_id:
                fmgf.write(f"PAPER_ID={paper_id}\n")
            if bool(s.get("ms2_conflict_flag", False)):
                fmgf.write("MS2_CONFLICT=True\n")
            for m, i in peaks:
                fmgf.write(f"{m:.5f} {i:.3f}\n")
            fmgf.write("END IONS\n\n")
            n_written += 1
    return n_written


def main():
    t0 = time.time()
    print("=== Building LipidCAT Reference Database v0.1.1 (from frozen v0.1.0) ===", flush=True)

    # Load frozen v0.1.0 baseline tables
    t0_dir = os.path.join(V010_ROOT, "tables")
    comp_df = pd.read_parquet(os.path.join(t0_dir, "compounds.parquet"))
    feat_df = pd.read_parquet(os.path.join(t0_dir, "features.parquet"))
    spec_df = pd.read_parquet(os.path.join(t0_dir, "spectra.parquet"))
    quar_df = pd.read_parquet(os.path.join(t0_dir, "quarantine_artifacts.parquet"))

    v010_counts = {
        "compounds": len(comp_df),
        "features": len(feat_df),
        "spectra": len(spec_df),
        "quarantine_artifacts": len(quar_df),
    }

    # ==========================================================================
    # FIX #1: Merge Paper 268 duplicate C12-LAS pair P0151 / P0156
    # Merge LCAT_E_NEG_0014 (P0156, LCAT_E_CMP_0141) -> LCAT_E_NEG_0008 (P0151, LCAT_E_CMP_0137)
    # ==========================================================================
    keep_fid = "LCAT_E_NEG_0008"
    drop_fid = "LCAT_E_NEG_0014"
    keep_f = feat_df[feat_df["feature_id"] == keep_fid].iloc[0]
    drop_f = feat_df[feat_df["feature_id"] == drop_fid].iloc[0]
    keep_cid = keep_f["compound_id"]
    drop_cid = drop_f["compound_id"]

    assert clean_str(keep_f["paper_id"]) == "P0151", f"Unexpected keep paper_id: {keep_f['paper_id']}"
    assert clean_str(drop_f["paper_id"]) == "P0156", f"Unexpected drop paper_id: {drop_f['paper_id']}"

    # Update feature LCAT_E_NEG_0008 metadata
    k_idx = feat_df.index[feat_df["feature_id"] == keep_fid][0]
    feat_df.at[k_idx, "paper_id"] = "P0151;P0156"
    # Union platforms_list cleanly
    p_union = []
    for p in (str(keep_f["platforms_list"]).split(";") + str(drop_f["platforms_list"]).split(";")):
        if p and p not in p_union:
            p_union.append(p)
    feat_df.at[k_idx, "platforms_list"] = ";".join(p_union)
    feat_df.at[k_idx, "n_platforms_detected"] = len(p_union)

    # Drop duplicate feature LCAT_E_NEG_0014
    feat_df = feat_df[feat_df["feature_id"] != drop_fid].reset_index(drop=True)

    # Update compound LCAT_E_CMP_0137 and drop LCAT_E_CMP_0141 (if no other features point to drop_cid)
    kc_idx = comp_df.index[comp_df["compound_id"] == keep_cid][0]
    comp_df.at[kc_idx, "paper_ids"] = "P0151;P0156"
    # Reassign any other features pointing to drop_cid (expected 0)
    other_in_drop = feat_df["compound_id"] == drop_cid
    if other_in_drop.any():
        feat_df.loc[other_in_drop, "compound_id"] = keep_cid
    comp_df = comp_df[comp_df["compound_id"] != drop_cid].reset_index(drop=True)
    # Recompute n_ion_features for keep_cid
    kc_idx = comp_df.index[comp_df["compound_id"] == keep_cid][0]
    comp_df.at[kc_idx, "n_ion_features"] = int((feat_df["compound_id"] == keep_cid).sum())

    # Deduplicate / reassign spectra from LCAT_E_NEG_0014 -> LCAT_E_NEG_0008
    # Ranking: quality_tier -> precursor_purity (NaN -> -1) -> ms2_snr -> max_ms2_bp
    both_mask = spec_df["feature_id"].isin([keep_fid, drop_fid])
    both_specs = spec_df[both_mask].copy()

    reassigned_specs = []
    superseded_specs = []
    drop_spec_ids = set()

    for key, grp in both_specs.groupby(["instrument", "acq_mode", "collision_energy"]):
        if len(grp) == 1:
            r = grp.iloc[0]
            if r["feature_id"] == drop_fid:
                reassigned_specs.append({
                    "spectrum_id": r["spectrum_id"],
                    "from_feature": drop_fid,
                    "to_feature": keep_fid,
                    "key": list(key),
                    "reason": "unique_instrument_acq_ce_from_P0156",
                })
        else:
            # Rank candidates: quality_tier > precursor_purity > ms2_snr > max_ms2_bp
            def rank_row(row):
                tr = TIER_RANK.get(row["quality_tier"], 0)
                pur = float(row["precursor_purity"]) if pd.notna(row["precursor_purity"]) else -1.0
                snr = float(row["ms2_snr"]) if pd.notna(row["ms2_snr"]) else -1.0
                bp = float(row["max_ms2_bp"]) if pd.notna(row["max_ms2_bp"]) else -1.0
                return (tr, pur, snr, bp)

            ordered = sorted(grp.to_dict("records"), key=rank_row, reverse=True)
            winner = ordered[0]
            if winner["feature_id"] == drop_fid:
                reassigned_specs.append({
                    "spectrum_id": winner["spectrum_id"],
                    "from_feature": drop_fid,
                    "to_feature": keep_fid,
                    "key": list(key),
                    "reason": "higher_tier_purity_snr_over_P0151",
                })
            for loser in ordered[1:]:
                drop_spec_ids.add(loser["spectrum_id"])
                superseded_specs.append({
                    "superseded_spectrum_id": loser["spectrum_id"],
                    "superseded_from_feature": loser["feature_id"],
                    "retained_spectrum_id": winner["spectrum_id"],
                    "key": list(key),
                    "superseded_tier": loser["quality_tier"],
                    "retained_tier": winner["quality_tier"],
                    "superseded_purity": loser["precursor_purity"] if pd.notna(loser["precursor_purity"]) else None,
                    "retained_purity": winner["precursor_purity"] if pd.notna(winner["precursor_purity"]) else None,
                })

    # Apply spectrum reassignment & drops
    spec_df = spec_df[~spec_df["spectrum_id"].isin(drop_spec_ids)].copy().reset_index(drop=True)
    spec_df.loc[spec_df["feature_id"] == drop_fid, "feature_id"] = keep_fid

    # Recompute cross_plat_ms2_max_cos, ms2_conflict_flag, is_primary_representative for keep_fid
    k_idx = feat_df.index[feat_df["feature_id"] == keep_fid][0]
    k_pmz = float(feat_df.at[k_idx, "canonical_mz"])
    k_grp = spec_df[spec_df["feature_id"] == keep_fid]
    spec_df.loc[k_grp.index, "cross_plat_ms2_max_cos"] = np.nan
    spec_df.loc[k_grp.index, "ms2_conflict_flag"] = False
    spec_df.loc[k_grp.index, "is_primary_representative"] = False

    a40 = k_grp[(k_grp["quality_tier"] == "A_High") & (k_grp["collision_energy"].isin(CE40_SET))]
    if len(a40) >= 2 and a40["instrument"].nunique() >= 2:
        idxs = a40.index.tolist()
        pks_c = {i: json.loads(spec_df.at[i, "peaks_json"]) for i in idxs}
        for i in idxs:
            inst_i = spec_df.at[i, "instrument"]
            other_cos, other_inf = [], []
            for j in idxs:
                if spec_df.at[j, "instrument"] == inst_i:
                    continue
                cv, na, nb = cosine_ge85_noprec(pks_c[i], pks_c[j], k_pmz)
                if pd.notna(cv):
                    other_cos.append(cv)
                    if na >= 3 and nb >= 3:
                        other_inf.append(cv)
            if other_cos:
                spec_df.at[i, "cross_plat_ms2_max_cos"] = round(float(max(other_cos)), 4)
            if other_inf and max(other_inf) < 0.30:
                spec_df.at[i, "ms2_conflict_flag"] = True

    cand_p = k_grp[k_grp["quality_tier"] == "A_High"]
    if len(cand_p) > 0:
        best_i = max(
            cand_p.index,
            key=lambda i: (
                1 if spec_df.at[i, "collision_energy"] in CE40_SET else 0,
                0 if spec_df.at[i, "acq_mode"] == "Targeted_CID_2023CSV" else 1,
                float(spec_df.at[i, "cross_plat_ms2_max_cos"]) if pd.notna(spec_df.at[i, "cross_plat_ms2_max_cos"]) else -1.0,
                float(spec_df.at[i, "precursor_purity"]) if pd.notna(spec_df.at[i, "precursor_purity"]) else 0.5,
                float(spec_df.at[i, "ms2_snr"]) if pd.notna(spec_df.at[i, "ms2_snr"]) else 0.0,
            ),
        )
        spec_df.at[best_i, "is_primary_representative"] = True

    # Refresh feature-level summary counts for keep_fid
    k_grp = spec_df[spec_df["feature_id"] == keep_fid]
    feat_df.at[k_idx, "n_spectra_total"] = len(k_grp)
    feat_df.at[k_idx, "n_spectra_AHigh"] = int((k_grp["quality_tier"] == "A_High").sum())
    feat_df.at[k_idx, "best_ms2_tier"] = max(k_grp["quality_tier"], key=lambda t: TIER_RANK.get(t, 0))
    feat_df.at[k_idx, "ms2_conflict_flag"] = bool(k_grp["ms2_conflict_flag"].any())

    print(
        f"Fix #1 applied: merged {drop_fid} (P0156) -> {keep_fid} (P0151;P0156) | "
        f"reassigned={len(reassigned_specs)}, superseded={len(superseded_specs)} | "
        f"merged n_spectra={len(k_grp)} (A_High={feat_df.at[k_idx, 'n_spectra_AHigh']})",
        flush=True,
    )

    # ==========================================================================
    # FIX #2: Preserve raw spectra.obs_prec_mz, add prec_offset_ppm, set canonical
    # precursor_mz for MSP/MGF exports, and guard peak cap <= canonical_mz + 2.0 Da
    # ==========================================================================
    feat_mz_map = dict(zip(feat_df["feature_id"], feat_df["canonical_mz"]))
    obs_prec_list = spec_df["precursor_mz"].astype(float).values
    canon_prec_list = np.array([float(feat_mz_map[fid]) for fid in spec_df["feature_id"].values], dtype=np.float64)
    off_ppm_list = np.round((obs_prec_list - canon_prec_list) / canon_prec_list * 1e6, 2)

    spec_df["obs_prec_mz"] = np.round(obs_prec_list, 5)
    spec_df["prec_offset_ppm"] = off_ppm_list
    spec_df["precursor_mz"] = np.round(canon_prec_list, 5)

    # Guard: ensure 0 peaks exceed canonical_mz + 2.000 Da after adopting canonical_mz!
    n_trimmed_specs = 0
    for idx in spec_df.index:
        cmz = float(spec_df.at[idx, "precursor_mz"])
        pts = json.loads(spec_df.at[idx, "peaks_json"])
        kept = [p for p in pts if p[0] <= cmz + 2.0]
        if len(kept) != len(pts) and len(kept) > 0:
            bp = max(p[1] for p in kept)
            kept = [[round(p[0], 5), round(p[1] / bp * 100.0, 3)] for p in kept]
            spec_df.at[idx, "peaks_json"] = json.dumps(kept)
            spec_df.at[idx, "n_peaks"] = len(kept)
            n_trimmed_specs += 1

    # Reorder spectra columns cleanly
    col_order = [
        "spectrum_id", "feature_id", "polarity", "instrument", "analyzer_type",
        "acq_mode", "collision_energy", "precursor_mz", "obs_prec_mz", "prec_offset_ppm",
        "obs_rt_min", "dionex_rt_min", "quality_tier", "precursor_purity",
        "ms2_snr", "max_ms2_bp", "low_mass_cutoff_da", "precursor_int_frac",
        "precursor_iso_frac", "n_peaks", "n_non_prec_gt5pct", "source_spectrum_id",
        "peaks_json", "cross_plat_ms2_max_cos", "ms2_conflict_flag", "is_primary_representative",
    ]
    spec_df = spec_df[col_order]

    # Verify the 3 Exploris Neg targets specifically
    neg3_check = []
    for fid_chk in ["LCAT_E_NEG_0013", "LCAT_E_NEG_0022", "LCAT_E_NEG_0031"]:
        sub_c = spec_df[(spec_df["feature_id"] == fid_chk) & (spec_df["instrument"] == "Thermo_Exploris240")]
        for _, r in sub_c.iterrows():
            neg3_check.append({
                "feature_id": fid_chk,
                "spectrum_id": r["spectrum_id"],
                "exported_canonical_mz": float(r["precursor_mz"]),
                "obs_prec_mz": float(r["obs_prec_mz"]),
                "prec_offset_ppm": float(r["prec_offset_ppm"]),
            })
    print(f"Fix #2 applied: canonical_mz exported on all {len(spec_df)} spectra (trimmed >canon+2.0 Da on {n_trimmed_specs} spectra).", flush=True)
    for item in neg3_check:
        print(f"  Verified Exploris target: {item}", flush=True)

    # ==========================================================================
    # EXPORT PARQUET, CSV, SQLITE
    # ==========================================================================
    for name, df in [
        ("compounds", comp_df),
        ("features", feat_df),
        ("spectra", spec_df),
        ("quarantine_artifacts", quar_df),
    ]:
        df.to_parquet(os.path.join(V011_TABLES, f"{name}.parquet"), index=False)
        df.to_csv(os.path.join(V011_TABLES, f"{name}.csv"), index=False)

    if os.path.exists(V011_SQLITE):
        os.remove(V011_SQLITE)
    conn = sqlite3.connect(V011_SQLITE)
    conn.execute("PRAGMA foreign_keys = ON;")
    conn.executescript(
        """
        CREATE TABLE compounds (
            compound_id TEXT PRIMARY KEY,
            paper_ids TEXT,
            polarities TEXT,
            n_ion_features INTEGER,
            rep_mz REAL,
            canonical_rt_dionex_min REAL,
            structural_name TEXT,
            formula TEXT,
            smiles TEXT,
            inchikey TEXT,
            chemical_class TEXT,
            annotation_level TEXT,
            is_endogenous_lipid_mimic INTEGER,
            recommended_action TEXT,
            homologue_series_id TEXT,
            homologue_step_name TEXT
        );
        CREATE TABLE features (
            feature_id TEXT PRIMARY KEY,
            compound_id TEXT NOT NULL REFERENCES compounds(compound_id),
            polarity TEXT NOT NULL,
            source_origin TEXT,
            paper_id TEXT,
            known_adduct_parent_paper_id TEXT,
            canonical_mz REAL NOT NULL,
            paper_mz REAL,
            charge INTEGER,
            adduct TEXT,
            canonical_rt_dionex_min REAL NOT NULL,
            rt_bruker_min REAL,
            rt_qehf_min REAL,
            rt_agilent_min REAL,
            rt_agilent_source TEXT,
            rt_exploris_min REAL,
            rt_exploris_source TEXT,
            n_platforms_detected INTEGER,
            platforms_list TEXT,
            blank_evidence_tier TEXT,
            solvent_overlap_flag INTEGER,
            solvent_overlap_source TEXT,
            is_endogenous_lipid_mimic INTEGER,
            recommended_action TEXT,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER
        );
        CREATE TABLE spectra (
            spectrum_id TEXT PRIMARY KEY,
            feature_id TEXT NOT NULL REFERENCES features(feature_id),
            polarity TEXT NOT NULL,
            instrument TEXT NOT NULL,
            analyzer_type TEXT NOT NULL,
            acq_mode TEXT NOT NULL,
            collision_energy TEXT NOT NULL,
            precursor_mz REAL NOT NULL,
            obs_prec_mz REAL NOT NULL,
            prec_offset_ppm REAL,
            obs_rt_min REAL,
            dionex_rt_min REAL,
            quality_tier TEXT NOT NULL,
            precursor_purity REAL,
            ms2_snr REAL,
            max_ms2_bp REAL,
            low_mass_cutoff_da REAL,
            precursor_int_frac REAL,
            precursor_iso_frac REAL,
            n_peaks INTEGER,
            n_non_prec_gt5pct INTEGER,
            source_spectrum_id TEXT,
            peaks_json TEXT NOT NULL,
            cross_plat_ms2_max_cos REAL,
            ms2_conflict_flag INTEGER,
            is_primary_representative INTEGER
        );
        CREATE TABLE quarantine_artifacts (
            artifact_id TEXT PRIMARY KEY,
            artifact_type TEXT NOT NULL,
            polarity TEXT,
            mz REAL,
            rt_dionex_min REAL,
            paper_id TEXT,
            name TEXT,
            adduct TEXT,
            reason TEXT,
            source TEXT
        );
        CREATE TABLE library_metadata (
            key TEXT PRIMARY KEY,
            value TEXT
        );
        CREATE INDEX idx_features_mz_rt ON features(polarity, canonical_mz, canonical_rt_dionex_min);
        CREATE INDEX idx_features_cmp ON features(compound_id);
        CREATE INDEX idx_spectra_feat ON spectra(feature_id, quality_tier);
        """
    )
    comp_df.to_sql("compounds", conn, if_exists="append", index=False)
    feat_df.to_sql("features", conn, if_exists="append", index=False)
    spec_df.to_sql("spectra", conn, if_exists="append", index=False)
    quar_df.to_sql("quarantine_artifacts", conn, if_exists="append", index=False)

    meta_kv = [
        ("version", "v0.1.1"),
        ("baseline_version", "v0.1.0"),
        ("build_timestamp_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
        ("n_compounds", str(len(comp_df))),
        ("n_features", str(len(feat_df))),
        ("n_spectra", str(len(spec_df))),
        ("n_quarantine", str(len(quar_df))),
        ("fix_1", "Merged Paper 268 duplicate C12-LAS pair P0151/P0156 into LCAT_E_NEG_0008 (LCAT_E_CMP_0137)"),
        ("fix_2", "Exported Orbitrap-anchored features.canonical_mz as MSP PRECURSORMZ / MGF PEPMASS with raw obs_prec_mz & prec_offset_ppm preserved"),
    ]
    conn.executemany("INSERT INTO library_metadata(key, value) VALUES (?, ?)", meta_kv)
    conn.commit()
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    conn.close()
    assert len(fk_err) == 0, f"SQLite FK violations: {fk_err[:5]}"

    # ==========================================================================
    # EXPORT MSP & MGF LIBRARIES
    # ==========================================================================
    feat_map = feat_df.set_index("feature_id").to_dict("index")
    comp_map = comp_df.set_index("compound_id").to_dict("index")

    lib_counts = {}
    for pol, pol_full in [("Pos", "Positive"), ("Neg", "Negative")]:
        pspec = spec_df[spec_df["polarity"] == pol]
        core = pspec[(pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"])]
        ext = pspec[pspec["quality_tier"].isin(["A_High", "B1_Chimeric", "B2_LowFrag"])]

        n_core = write_standard_msp_and_mgf_v011(
            core, feat_map, comp_map,
            os.path.join(V011_LIBS, f"LipidCAT_v0.1.1_{pol}_Core_AHigh.msp"),
            os.path.join(V011_LIBS, f"LipidCAT_v0.1.1_{pol}_Core_AHigh.mgf"),
            pol_full,
        )
        n_ext = write_standard_msp_and_mgf_v011(
            ext, feat_map, comp_map,
            os.path.join(V011_LIBS, f"LipidCAT_v0.1.1_{pol}_Extended.msp"),
            os.path.join(V011_LIBS, f"LipidCAT_v0.1.1_{pol}_Extended.mgf"),
            pol_full,
        )
        lib_counts[f"{pol}_Core_AHigh"] = n_core
        lib_counts[f"{pol}_Extended"] = n_ext
        print(f"  Exported {pol}: Core_AHigh={n_core} (MSP+MGF), Extended={n_ext} (MSP+MGF)", flush=True)

    # Copy Quarantine Ringing Artifacts MSP cleanly to v0.1.1 naming
    src_qmsp = os.path.join(V010_ROOT, "libraries", "LipidCAT_Eppendorf_v1_Quarantine_RingingArtifacts.msp")
    dst_qmsp = os.path.join(V011_LIBS, "LipidCAT_v0.1.1_Quarantine_RingingArtifacts.msp")
    shutil.copy2(src_qmsp, dst_qmsp)
    with open(dst_qmsp, "r", encoding="utf-8") as fq:
        n_qmsp = sum(1 for ln in fq if ln.startswith("NAME:"))
    lib_counts["Quarantine_RingingArtifacts_MSP"] = n_qmsp

    summary = {
        "version": "v0.1.1",
        "baseline_version": "v0.1.0",
        "v010_counts": v010_counts,
        "v011_counts": {
            "compounds": len(comp_df),
            "features": len(feat_df),
            "features_pos": int((feat_df["polarity"] == "Pos").sum()),
            "features_neg": int((feat_df["polarity"] == "Neg").sum()),
            "spectra": len(spec_df),
            "quarantine_artifacts": len(quar_df),
        },
        "confidence_tiers": feat_df["confidence_tier"].value_counts().to_dict(),
        "spectra_tiers": spec_df["quality_tier"].value_counts().to_dict(),
        "ms2_conflict_count": int(spec_df["ms2_conflict_flag"].sum()),
        "endogenous_mimic_compounds": int(comp_df["is_endogenous_lipid_mimic"].sum()),
        "homologue_chains": int(comp_df[comp_df["homologue_series_id"] != ""]["homologue_series_id"].nunique()),
        "fix1_p0151_p0156_merge": {
            "retained_feature_id": keep_fid,
            "merged_feature_id": drop_fid,
            "retained_compound_id": keep_cid,
            "removed_compound_id": drop_cid,
            "updated_paper_id": "P0151;P0156",
            "reassigned_spectra": reassigned_specs,
            "superseded_spectra": superseded_specs,
        },
        "fix2_canonical_precursor_mz": {
            "n_spectra_trimmed_gt_canon_plus_2da": n_trimmed_specs,
            "verified_exploris_neg_targets": neg3_check,
        },
        "library_exports": lib_counts,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(os.path.join(V011_ROOT, "build_summary_v0.1.1.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\nLipidCAT v0.1.1 build finished in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
