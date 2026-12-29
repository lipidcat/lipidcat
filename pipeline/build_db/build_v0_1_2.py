"""
LEGACY HISTORICAL PATCH SCRIPT (v0.1.1 -> v0.1.2, 2026-12-17).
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

V011_ROOT = str(_REPO_ROOT / "ref_db/v0.1.1")
V012_ROOT = str(_REPO_ROOT / "ref_db/v0.1.2")
V012_TABLES = os.path.join(V012_ROOT, "tables")
V012_LIBS = os.path.join(V012_ROOT, "libraries")
V012_SQLITE = os.path.join(V012_ROOT, "lipid_cat_v0.1.2.sqlite")

os.makedirs(V012_TABLES, exist_ok=True)
os.makedirs(V012_LIBS, exist_ok=True)

CONFIRMED_ANNOT_LEVELS = {
    "MS2_confirmed_Paper",
    "Known_adduct_or_TableS8_of_Paper",
    "Level1_Standard",
    "Level2a_MS2_Library",
}
ROLE_RANK = {
    "PRIMARY_MS2_CORE": 3,
    "PRIMARY_MS2_EXTENDED": 2,
    "CANDIDATE_MS1_POOL": 1,
}


def clean_str(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return ""
    s = str(val).strip()
    if s.lower() in ("nan", "none", "null", "na", "n/a"):
        return ""
    return re.sub(r"\s+", " ", s)


def classify_action_3tier(is_mimic, annot_level):
    if bool(is_mimic):
        return "WARN_QUANT_INTERFERENCE"
    if clean_str(annot_level) in CONFIRMED_ANNOT_LEVELS:
        return "EXCLUDE_CONFIRMED_EXOGENOUS"
    return "EXCLUDE_UNANNOTATED_LEACHABLE"


def write_standard_msp_and_mgf_v012(spec_df, feat_map, comp_map, msp_path, mgf_path, polarity):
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
            action = clean_str(s["recommended_action"])
            role = clean_str(f["library_role"])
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
                "VERSION=v0.1.2",
                f"LIBRARY_ROLE={role}",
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
            fmgf.write("VERSION=v0.1.2\n")
            fmgf.write(f"LIBRARY_ROLE={role}\n")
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
    print("=== Building LipidCAT Reference Database v0.1.2 (from frozen v0.1.1) ===", flush=True)

    t1_dir = os.path.join(V011_ROOT, "tables")
    comp_df = pd.read_parquet(os.path.join(t1_dir, "compounds.parquet"))
    feat_df = pd.read_parquet(os.path.join(t1_dir, "features.parquet"))
    spec_df = pd.read_parquet(os.path.join(t1_dir, "spectra.parquet"))
    quar_df = pd.read_parquet(os.path.join(t1_dir, "quarantine_artifacts.parquet"))

    # ==========================================================================
    # STANDARD #1: 3-Tier Action Labels (0 generic EXCLUDE_CONTAMINANT remaining!)
    # ==========================================================================
    comp_df["recommended_action"] = [
        classify_action_3tier(m, a)
        for m, a in zip(comp_df["is_endogenous_lipid_mimic"], comp_df["annotation_level"])
    ]
    cmp_action_map = dict(zip(comp_df["compound_id"], comp_df["recommended_action"]))
    feat_df["recommended_action"] = [cmp_action_map[cid] for cid in feat_df["compound_id"]]
    feat_action_map = dict(zip(feat_df["feature_id"], feat_df["recommended_action"]))
    spec_df["recommended_action"] = [feat_action_map[fid] for fid in spec_df["feature_id"]]

    # ==========================================================================
    # STANDARD #2: Explicit Split — Primary MS2 Library vs MS1 Candidate Pool
    # ==========================================================================
    # Compute exact Core_AHigh and Extended exported spectrum counts per feature
    core_mask = (spec_df["quality_tier"] == "A_High") & (~spec_df["ms2_conflict_flag"])
    ext_mask = spec_df["quality_tier"].isin(["A_High", "B1_Chimeric", "B2_LowFrag"])
    core_counts = spec_df[core_mask].groupby("feature_id").size().to_dict()
    ext_counts = spec_df[ext_mask].groupby("feature_id").size().to_dict()

    roles = []
    substatuses = []
    for _, fr in feat_df.iterrows():
        fid = fr["feature_id"]
        n_core = int(core_counts.get(fid, 0))
        n_ext = int(ext_counts.get(fid, 0))
        n_tot = int(fr["n_spectra_total"])
        if n_core >= 1:
            roles.append("PRIMARY_MS2_CORE")
            substatuses.append("Primary_Core_AHigh")
        elif n_ext >= 1:
            roles.append("PRIMARY_MS2_EXTENDED")
            substatuses.append("Primary_Extended_B1_B2_or_Conflict")
        else:
            roles.append("CANDIDATE_MS1_POOL")
            substatuses.append("MS1_Only" if n_tot == 0 else "C_LowSignal_Only")

    feat_df["library_role"] = roles
    feat_df["n_spectra_core_AHigh"] = [int(core_counts.get(fid, 0)) for fid in feat_df["feature_id"]]
    feat_df["n_spectra_extended"] = [int(ext_counts.get(fid, 0)) for fid in feat_df["feature_id"]]
    feat_df["candidate_substatus"] = substatuses

    # Propagate compound-level library_role (highest role among its features)
    cmp_role = {}
    for cid, grp in feat_df.groupby("compound_id"):
        best_r = max(grp["library_role"], key=lambda r: ROLE_RANK[r])
        cmp_role[cid] = best_r
    comp_df["library_role"] = [cmp_role[cid] for cid in comp_df["compound_id"]]

    # Create explicitly separated partition tables
    primary_df = feat_df[feat_df["library_role"].isin(["PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED"])].copy().reset_index(drop=True)
    cand_df = feat_df[feat_df["library_role"] == "CANDIDATE_MS1_POOL"].copy().reset_index(drop=True)
    assert len(primary_df) + len(cand_df) == len(feat_df), "Partition size mismatch!"

    print("3-Tier Actions (compounds):", comp_df["recommended_action"].value_counts().to_dict(), flush=True)
    print("3-Tier Actions (features): ", feat_df["recommended_action"].value_counts().to_dict(), flush=True)
    print("Library Roles  (features): ", feat_df["library_role"].value_counts().to_dict(), flush=True)
    print("Library Roles  (compounds):", comp_df["library_role"].value_counts().to_dict(), flush=True)
    print("Candidate Pool substatus:  ", cand_df["candidate_substatus"].value_counts().to_dict(), flush=True)

    # ==========================================================================
    # EXPORT ALL 6 TABLES TO PARQUET & CSV
    # ==========================================================================
    tables = [
        ("compounds", comp_df),
        ("features", feat_df),
        ("spectra", spec_df),
        ("quarantine_artifacts", quar_df),
        ("primary_ms2_features", primary_df),
        ("ms1_candidate_pool", cand_df),
    ]
    for name, df in tables:
        df.to_parquet(os.path.join(V012_TABLES, f"{name}.parquet"), index=False)
        df.to_csv(os.path.join(V012_TABLES, f"{name}.csv"), index=False)

    # ==========================================================================
    # EXPORT NORMALIZED SQLITE DATABASE (with primary_ms2_features & ms1_candidate_pool!)
    # ==========================================================================
    if os.path.exists(V012_SQLITE):
        os.remove(V012_SQLITE)
    conn = sqlite3.connect(V012_SQLITE)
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
            recommended_action TEXT NOT NULL,
            homologue_series_id TEXT,
            homologue_step_name TEXT,
            library_role TEXT NOT NULL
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
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
        );
        CREATE TABLE primary_ms2_features (
            feature_id TEXT PRIMARY KEY REFERENCES features(feature_id),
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
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
        );
        CREATE TABLE ms1_candidate_pool (
            feature_id TEXT PRIMARY KEY REFERENCES features(feature_id),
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
            recommended_action TEXT NOT NULL,
            confidence_tier TEXT,
            n_spectra_total INTEGER,
            n_spectra_AHigh INTEGER,
            best_ms2_tier TEXT,
            ms2_conflict_flag INTEGER,
            library_role TEXT NOT NULL,
            n_spectra_core_AHigh INTEGER,
            n_spectra_extended INTEGER,
            candidate_substatus TEXT NOT NULL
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
            is_primary_representative INTEGER,
            recommended_action TEXT NOT NULL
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
        CREATE INDEX idx_features_role ON features(library_role, recommended_action);
        CREATE INDEX idx_spectra_feat ON spectra(feature_id, quality_tier);
        """
    )
    for name, df in tables:
        df.to_sql(name, conn, if_exists="append", index=False)

    meta_kv = [
        ("version", "v0.1.2"),
        ("baseline_version", "v0.1.1"),
        ("build_timestamp_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
        ("n_compounds", str(len(comp_df))),
        ("n_features", str(len(feat_df))),
        ("n_primary_ms2_features", str(len(primary_df))),
        ("n_ms1_candidate_pool", str(len(cand_df))),
        ("n_spectra", str(len(spec_df))),
        ("n_quarantine", str(len(quar_df))),
        ("standard_1", "3-tier action labels: WARN_QUANT_INTERFERENCE / EXCLUDE_CONFIRMED_EXOGENOUS / EXCLUDE_UNANNOTATED_LEACHABLE"),
        ("standard_2", "Explicit Primary MS2 Library (PRIMARY_MS2_CORE + PRIMARY_MS2_EXTENDED) vs MS1 Candidate Pool (CANDIDATE_MS1_POOL)"),
    ]
    conn.executemany("INSERT INTO library_metadata(key, value) VALUES (?, ?)", meta_kv)
    conn.commit()
    fk_err = conn.execute("PRAGMA foreign_key_check;").fetchall()
    conn.close()
    assert len(fk_err) == 0, f"SQLite FK violations: {fk_err[:5]}"

    # ==========================================================================
    # EXPORT v0.1.2 MSP & MGF LIBRARIES
    # ==========================================================================
    feat_map = feat_df.set_index("feature_id").to_dict("index")
    comp_map = comp_df.set_index("compound_id").to_dict("index")

    lib_counts = {}
    for pol, pol_full in [("Pos", "Positive"), ("Neg", "Negative")]:
        pspec = spec_df[spec_df["polarity"] == pol]
        core = pspec[(pspec["quality_tier"] == "A_High") & (~pspec["ms2_conflict_flag"])]
        ext = pspec[pspec["quality_tier"].isin(["A_High", "B1_Chimeric", "B2_LowFrag"])]

        n_core = write_standard_msp_and_mgf_v012(
            core, feat_map, comp_map,
            os.path.join(V012_LIBS, f"LipidCAT_v0.1.2_{pol}_Core_AHigh.msp"),
            os.path.join(V012_LIBS, f"LipidCAT_v0.1.2_{pol}_Core_AHigh.mgf"),
            pol_full,
        )
        n_ext = write_standard_msp_and_mgf_v012(
            ext, feat_map, comp_map,
            os.path.join(V012_LIBS, f"LipidCAT_v0.1.2_{pol}_Extended.msp"),
            os.path.join(V012_LIBS, f"LipidCAT_v0.1.2_{pol}_Extended.mgf"),
            pol_full,
        )
        lib_counts[f"{pol}_Core_AHigh"] = n_core
        lib_counts[f"{pol}_Extended"] = n_ext
        print(f"  Exported {pol}: Core_AHigh={n_core} (MSP+MGF), Extended={n_ext} (MSP+MGF)", flush=True)

    src_qmsp = os.path.join(V011_ROOT, "libraries", "LipidCAT_v0.1.1_Quarantine_RingingArtifacts.msp")
    dst_qmsp = os.path.join(V012_LIBS, "LipidCAT_v0.1.2_Quarantine_RingingArtifacts.msp")
    shutil.copy2(src_qmsp, dst_qmsp)
    with open(dst_qmsp, "r", encoding="utf-8") as fq:
        lib_counts["Quarantine_RingingArtifacts_MSP"] = sum(1 for ln in fq if ln.startswith("NAME:"))

    summary = {
        "version": "v0.1.2",
        "baseline_version": "v0.1.1",
        "counts": {
            "compounds": len(comp_df),
            "features": len(feat_df),
            "features_pos": int((feat_df["polarity"] == "Pos").sum()),
            "features_neg": int((feat_df["polarity"] == "Neg").sum()),
            "primary_ms2_features": len(primary_df),
            "primary_ms2_pos": int((primary_df["polarity"] == "Pos").sum()),
            "primary_ms2_neg": int((primary_df["polarity"] == "Neg").sum()),
            "ms1_candidate_pool": len(cand_df),
            "ms1_candidate_pos": int((cand_df["polarity"] == "Pos").sum()),
            "ms1_candidate_neg": int((cand_df["polarity"] == "Neg").sum()),
            "spectra": len(spec_df),
            "quarantine_artifacts": len(quar_df),
        },
        "library_roles_features": feat_df["library_role"].value_counts().to_dict(),
        "library_roles_compounds": comp_df["library_role"].value_counts().to_dict(),
        "candidate_substatus": cand_df["candidate_substatus"].value_counts().to_dict(),
        "actions_compounds": comp_df["recommended_action"].value_counts().to_dict(),
        "actions_features": feat_df["recommended_action"].value_counts().to_dict(),
        "actions_spectra": spec_df["recommended_action"].value_counts().to_dict(),
        "spectra_tiers": spec_df["quality_tier"].value_counts().to_dict(),
        "confidence_tiers": feat_df["confidence_tier"].value_counts().to_dict(),
        "library_exports": lib_counts,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(os.path.join(V012_ROOT, "build_summary_v0.1.2.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\nLipidCAT v0.1.2 build finished in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
