"""
Lipid CAT v0.3.0 — SIRIUS 6.6.4 Summary Parser & PlastChem/LMSD Integrator
==========================================================================
Parses SIRIUS 6.6.4 `write-summaries` TSV outputs (`formula_identifications.tsv`,
`formula_identifications_top-5.tsv`, `structure_identifications.tsv`,
`structure_identifications_top-5.tsv`, `canopus_formula_summary.tsv`) across one
or more batch directories (plus optional dedicated `PlastChemV030` structure pass)
into clean unified tables keyed by `feature_id`.

Outputs (gitignored):
  processed_data/exploration/05_v030_annotation/sirius/
    - sirius6_parsed_summary.parquet
    - sirius6_parsed_summary.csv
    - sirius6_run_summary.json
"""

import os
import re
import sys
import json
import time
import argparse
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import inchi as rd_inchi

warnings.filterwarnings("ignore")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
BASE_V030 = os.path.join(REPO_ROOT, "processed_data", "exploration", "05_v030_annotation")
SIRIUS_DIR = os.path.join(BASE_V030, "sirius")
SUSPECT_DIR = os.path.join(BASE_V030, "suspects")


def clean_str(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    s = str(v).strip()
    if s.lower() in ("nan", "none", "null", "n/a", "na"):
        return ""
    return s


def safe_float(v):
    try:
        f = float(v)
        return f if np.isfinite(f) else np.nan
    except Exception:
        return np.nan


def load_suspect_and_lmsd():
    ik14_to_dbs = defaultdict(set)
    ik14_pm = set()
    specs = [
        ("S119_PLASTCHEM", "S119_PLASTCHEM.csv", ["InChIKey"], True),
        ("S133_MPLEACH", "S133_MPLEACH.csv", ["InChIKey"], True),
        ("S77_FCCDB", "S77_FCCDB.csv", ["InChIKey"], False),
        ("S47_ECHAPLASTICS", "S47_ECHAPLASTICS.csv", ["INCHIKEY"], False),
        ("S48_CPPDB_A", "S48_CPPDB_A.csv", ["INCHIKEY"], False),
        ("S49_CPPDB_B", "S49_CPPDB_B.csv", ["INCHIKEY"], False),
        ("S0_SUSDAT", "S0_SUSDAT.csv", ["StdInChIKey", "MS_Ready_StdInChIKey"], False),
    ]
    for db, fn, cols, is_pm in specs:
        fp = os.path.join(SUSPECT_DIR, fn)
        if not os.path.exists(fp):
            continue
        try:
            df = pd.read_csv(fp, usecols=lambda c: c in cols, low_memory=False, encoding="utf-8-sig")
        except Exception:
            df = pd.read_csv(fp, usecols=lambda c: c in cols, low_memory=False, encoding="latin1")
        for c in cols:
            if c not in df.columns:
                continue
            for val in df[c].dropna().astype(str):
                s = val.strip()[:14].upper()
                if len(s) == 14 and s.isalpha():
                    ik14_to_dbs[s].add(db)
                    if is_pm:
                        ik14_pm.add(s)

    lmsd = {}
    lp = os.path.join(SUSPECT_DIR, "lmsd_parsed.csv")
    if os.path.exists(lp):
        ldf = pd.read_csv(lp, low_memory=False)
        for r in ldf.itertuples(index=False):
            ik = clean_str(getattr(r, "inchikey14", "")).upper()
            if len(ik) == 14 and ik not in lmsd:
                lmsd[ik] = f"{clean_str(getattr(r, 'category', ''))}/{clean_str(getattr(r, 'main_class', ''))}"
    return ik14_to_dbs, ik14_pm, lmsd


def parse_db_matched(links_str, ik14, ik14_to_dbs):
    dbs = []
    ls = clean_str(links_str)
    if "PlastChemV030" in ls or (ik14 and "S119_PLASTCHEM" in ik14_to_dbs.get(ik14, ())):
        dbs.append("PlastChemV030")
    if "NORMAN" in ls or (ik14 and len(ik14_to_dbs.get(ik14, ())) > 0):
        dbs.append("NORMAN")
    if "PUBCHEM" in ls:
        dbs.append("PUBCHEM")
    return ";".join(dbs)


def smiles_to_inchikey(smi):
    s = clean_str(smi)
    if not s:
        return ""
    try:
        mol = Chem.MolFromSmiles(s)
        if mol is not None:
            return rd_inchi.MolToInchiKey(mol)
    except Exception:
        pass
    return ""


def read_tsv_safe(path):
    if not path or not os.path.exists(path):
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t", low_memory=False)
    except Exception:
        return pd.DataFrame()


def parse_summary_dirs(summary_dirs, plastchem_dirs=None, out_dir=SIRIUS_DIR):
    t0 = time.time()
    ik14_to_dbs, ik14_pm, lmsd = load_suspect_and_lmsd()

    f_top1_list, f_top5_list, s_top1_list, s_top5_list, c_top1_list = [], [], [], [], []
    for sd in summary_dirs:
        if not os.path.isdir(sd):
            continue
        f_top1_list.append(read_tsv_safe(os.path.join(sd, "formula_identifications.tsv")))
        f_top5_list.append(read_tsv_safe(os.path.join(sd, "formula_identifications_top-5.tsv")))
        s_top1_list.append(read_tsv_safe(os.path.join(sd, "structure_identifications.tsv")))
        s_top5_list.append(read_tsv_safe(os.path.join(sd, "structure_identifications_top-5.tsv")))
        c_top1_list.append(read_tsv_safe(os.path.join(sd, "canopus_formula_summary.tsv")))

    pc_top1_list = []
    for pd_dir in (plastchem_dirs or []):
        if os.path.isdir(pd_dir):
            pc_top1_list.append(read_tsv_safe(os.path.join(pd_dir, "structure_identifications.tsv")))

    def concat_dedup(dfs, key="mappingFeatureId"):
        non_empty = [d for d in dfs if len(d) > 0 and key in d.columns]
        if not non_empty:
            return pd.DataFrame()
        df = pd.concat(non_empty, ignore_index=True)
        return df

    df_f1 = concat_dedup(f_top1_list)
    df_f5 = concat_dedup(f_top5_list)
    df_s1 = concat_dedup(s_top1_list)
    df_s5 = concat_dedup(s_top5_list)
    df_c1 = concat_dedup(c_top1_list)
    df_pc1 = concat_dedup(pc_top1_list)

    if len(df_f1) > 0:
        df_f1 = df_f1.drop_duplicates(subset=["mappingFeatureId"], keep="first")
    if len(df_s1) > 0:
        df_s1 = df_s1.drop_duplicates(subset=["mappingFeatureId"], keep="first")
    if len(df_c1) > 0:
        df_c1 = df_c1.drop_duplicates(subset=["mappingFeatureId"], keep="first")
    if len(df_pc1) > 0:
        df_pc1 = df_pc1.drop_duplicates(subset=["mappingFeatureId"], keep="first")

    all_fids = sorted(
        set(df_f1["mappingFeatureId"].dropna().astype(str) if len(df_f1) else [])
        | set(df_s1["mappingFeatureId"].dropna().astype(str) if len(df_s1) else [])
        | set(df_c1["mappingFeatureId"].dropna().astype(str) if len(df_c1) else [])
    )

    f1_map = {str(r["mappingFeatureId"]): r for _, r in df_f1.iterrows()} if len(df_f1) else {}
    s1_map = {str(r["mappingFeatureId"]): r for _, r in df_s1.iterrows()} if len(df_s1) else {}
    c1_map = {str(r["mappingFeatureId"]): r for _, r in df_c1.iterrows()} if len(df_c1) else {}
    pc1_map = {str(r["mappingFeatureId"]): r for _, r in df_pc1.iterrows()} if len(df_pc1) else {}

    f5_map = defaultdict(list)
    if len(df_f5):
        for _, r in df_f5.iterrows():
            fid = str(r["mappingFeatureId"])
            form = clean_str(r.get("molecularFormula"))
            add = clean_str(r.get("adduct")).replace(" ", "")
            sc = safe_float(r.get("SiriusScore"))
            if form:
                f5_map[fid].append(f"{form}{add}({sc:.1f})" if np.isfinite(sc) else f"{form}{add}")

    # Also find best PlastChem/MPLEACH structure candidate inside global top-5
    s5_pc_map = {}
    if len(df_s5):
        for _, r in df_s5.iterrows():
            fid = str(r["mappingFeatureId"])
            if fid in s5_pc_map:
                continue
            ik14 = clean_str(r.get("InChIkey2D")).upper()[:14]
            links = clean_str(r.get("links"))
            if "PlastChemV030" in links or (ik14 and ik14 in ik14_pm):
                s5_pc_map[fid] = r

    rows = []
    for fid in all_fids:
        fr = f1_map.get(fid, {})
        sr = s1_map.get(fid, {})
        cr = c1_map.get(fid, {})
        pcr = pc1_map.get(fid) if fid in pc1_map else s5_pc_map.get(fid, {})

        # Base feature_id (strips _3p09m/_3p59m/_6p72m/_7p17m split suffixes cleanly)
        base_fid = re.sub(r"_(?:\d+p\d+m)$", "", fid)

        csi_smi = clean_str(sr.get("smiles")) if len(sr) else ""
        csi_ik14 = clean_str(sr.get("InChIkey2D")).upper()[:14] if len(sr) else ""
        csi_ik = smiles_to_inchikey(csi_smi) if csi_smi else ""
        if not csi_ik14 and len(csi_ik) >= 14:
            csi_ik14 = csi_ik[:14]

        csi_links = clean_str(sr.get("links")) if len(sr) else ""
        csi_dbs = parse_db_matched(csi_links, csi_ik14, ik14_to_dbs)
        csi_sle = sorted(ik14_to_dbs.get(csi_ik14, ())) if csi_ik14 else []
        csi_in_pm = bool("PlastChemV030" in csi_dbs or (csi_ik14 and csi_ik14 in ik14_pm))
        csi_in_lmsd = bool(csi_ik14 and csi_ik14 in lmsd)
        csi_lmsd_cls = lmsd.get(csi_ik14, "") if csi_in_lmsd else ""

        pc_smi = clean_str(pcr.get("smiles")) if len(pcr) else ""
        pc_ik14 = clean_str(pcr.get("InChIkey2D")).upper()[:14] if len(pcr) else ""
        pc_ik = smiles_to_inchikey(pc_smi) if pc_smi else ""
        if not pc_ik14 and len(pc_ik) >= 14:
            pc_ik14 = pc_ik[:14]

        rows.append({
            "feature_id": fid,
            "base_feature_id": base_fid,
            "sirius_ion_mass": safe_float(fr.get("ionMass") if len(fr) else sr.get("ionMass") if len(sr) else np.nan),
            "sirius_rt_min": safe_float(fr.get("retentionTimeInMinutes") if len(fr) else np.nan),
            "sirius_top_formula": clean_str(fr.get("molecularFormula")) if len(fr) else "",
            "sirius_top_adduct": clean_str(fr.get("adduct")).replace(" ", "") if len(fr) else "",
            "sirius_score": safe_float(fr.get("SiriusScore")) if len(fr) else np.nan,
            "sirius_score_norm": safe_float(fr.get("SiriusScoreNormalized")) if len(fr) else np.nan,
            "zodiac_score": safe_float(fr.get("ZodiacScore")) if len(fr) else np.nan,
            "num_explained_peaks": int(fr.get("numExplainedPeaks")) if len(fr) and pd.notna(fr.get("numExplainedPeaks")) else np.nan,
            "explained_intensity": safe_float(fr.get("explainedIntensity")) if len(fr) else np.nan,
            "precursor_ppm_err": safe_float(fr.get("massErrorPrecursor(ppm)")) if len(fr) else np.nan,
            "sirius_top5_formulas": "; ".join(f5_map.get(fid, [])[:5]),
            "csi_top_name": clean_str(sr.get("name")) if len(sr) else "",
            "csi_top_formula": clean_str(sr.get("molecularFormula")) if len(sr) else "",
            "csi_top_adduct": clean_str(sr.get("adduct")).replace(" ", "") if len(sr) else "",
            "csi_top_smiles": csi_smi,
            "csi_top_inchikey": csi_ik,
            "csi_top_inchikey14": csi_ik14,
            "csi_score": safe_float(sr.get("CSI:FingerIDScore")) if len(sr) else np.nan,
            "cosmic_confidence_exact": safe_float(sr.get("ConfidenceScoreExact")) if len(sr) else np.nan,
            "cosmic_confidence_approx": safe_float(sr.get("ConfidenceScoreApproximate")) if len(sr) else np.nan,
            "csi_tanimoto": safe_float(sr.get("TanimotoSimilarity")) if len(sr) else np.nan,
            "csi_db_matched": csi_dbs,
            "csi_suspect_dbs": ";".join(csi_sle),
            "csi_in_plastchem_or_mpleach": csi_in_pm,
            "csi_in_lmsd": csi_in_lmsd,
            "csi_lmsd_class": csi_lmsd_cls,
            "plastchem_best_name": clean_str(pcr.get("name")) if len(pcr) else "",
            "plastchem_best_formula": clean_str(pcr.get("molecularFormula")) if len(pcr) else "",
            "plastchem_best_adduct": clean_str(pcr.get("adduct")).replace(" ", "") if len(pcr) else "",
            "plastchem_best_smiles": pc_smi,
            "plastchem_best_inchikey": pc_ik,
            "plastchem_best_inchikey14": pc_ik14,
            "plastchem_best_csi_score": safe_float(pcr.get("CSI:FingerIDScore")) if len(pcr) else np.nan,
            "plastchem_best_confidence": safe_float(pcr.get("ConfidenceScoreExact")) if len(pcr) else np.nan,
            "canopus_npc_pathway": clean_str(cr.get("NPC#pathway")) if len(cr) else "",
            "canopus_npc_pathway_prob": safe_float(cr.get("NPC#pathway Probability")) if len(cr) else np.nan,
            "canopus_npc_superclass": clean_str(cr.get("NPC#superclass")) if len(cr) else "",
            "canopus_npc_superclass_prob": safe_float(cr.get("NPC#superclass Probability")) if len(cr) else np.nan,
            "canopus_npc_class": clean_str(cr.get("NPC#class")) if len(cr) else "",
            "canopus_npc_class_prob": safe_float(cr.get("NPC#class Probability")) if len(cr) else np.nan,
            "canopus_cf_superclass": clean_str(cr.get("ClassyFire#superclass")) if len(cr) else "",
            "canopus_cf_superclass_prob": safe_float(cr.get("ClassyFire#superclass probability")) if len(cr) else np.nan,
            "canopus_cf_class": clean_str(cr.get("ClassyFire#class")) if len(cr) else "",
            "canopus_cf_class_prob": safe_float(cr.get("ClassyFire#class Probability")) if len(cr) else np.nan,
            "canopus_cf_subclass": clean_str(cr.get("ClassyFire#subclass")) if len(cr) else "",
            "canopus_cf_most_specific": clean_str(cr.get("ClassyFire#most specific class")) if len(cr) else "",
            "canopus_cf_most_specific_prob": safe_float(cr.get("ClassyFire#most specific class Probability")) if len(cr) else np.nan,
        })

    out_df = pd.DataFrame(rows)
    os.makedirs(out_dir, exist_ok=True)
    pq_path = os.path.join(out_dir, "sirius6_parsed_summary.parquet")
    csv_path = os.path.join(out_dir, "sirius6_parsed_summary.csv")
    out_df.to_parquet(pq_path, index=False)
    out_df.to_csv(csv_path, index=False, encoding="utf-8")

    n_tot = len(out_df)
    has_form = int((out_df["sirius_top_formula"] != "").sum()) if n_tot else 0
    has_csi = int((out_df["csi_top_name"] != "").sum()) if n_tot else 0
    has_pc_top1 = int(out_df["csi_in_plastchem_or_mpleach"].sum()) if n_tot else 0
    has_pc_any = int((out_df["plastchem_best_name"] != "").sum()) if n_tot else 0
    has_canopus = int((out_df["canopus_cf_class"] != "").sum()) if n_tot else 0
    high_cosmic = int((out_df["cosmic_confidence_exact"] >= 0.50).sum()) if n_tot else 0
    in_lmsd = int(out_df["csi_in_lmsd"].sum()) if n_tot else 0

    summary = {
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": round(time.time() - t0, 2),
        "sirius_version": "6.6.4",
        "summary_dirs_parsed": summary_dirs,
        "plastchem_dirs_parsed": plastchem_dirs or [],
        "counts": {
            "total_features_parsed": n_tot,
            "formula_identified": has_form,
            "csi_fingerid_identified": has_csi,
            "csi_cosmic_ge_050": high_cosmic,
            "csi_top1_in_plastchem_or_mpleach": has_pc_top1,
            "plastchem_candidate_any": has_pc_any,
            "canopus_cf_class_predicted": has_canopus,
            "csi_top1_in_lmsd_bio_flag": in_lmsd,
        },
        "top_canopus_cf_classes": (
            out_df[out_df["canopus_cf_class"] != ""]["canopus_cf_class"].value_counts().head(20).to_dict()
            if n_tot else {}
        ),
        "top_canopus_npc_superclasses": (
            out_df[out_df["canopus_npc_superclass"] != ""]["canopus_npc_superclass"].value_counts().head(15).to_dict()
            if n_tot else {}
        ),
        "top20_high_confidence_plastchem_hits": (
            json.loads(
                out_df[out_df["plastchem_best_name"] != ""]
                .sort_values(["plastchem_best_confidence", "plastchem_best_csi_score"], ascending=[False, False])
                .head(20)[[
                    "feature_id", "sirius_ion_mass", "sirius_top_formula", "plastchem_best_name",
                    "plastchem_best_formula", "plastchem_best_adduct", "plastchem_best_csi_score",
                    "plastchem_best_confidence", "canopus_cf_class", "csi_in_lmsd",
                ]]
                .to_json(orient="records")
            )
            if n_tot and has_pc_any else []
        ),
    }
    sum_path = os.path.join(out_dir, "sirius6_run_summary.json")
    with open(sum_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(
        f"PARSED SIRIUS 6.6.4: n={n_tot:,} | formula={has_form:,} | CSI={has_csi:,} "
        f"(COSMIC>=0.50: {high_cosmic:,}) | PlastChem top1={has_pc_top1:,} / any={has_pc_any:,} | "
        f"CANOPUS={has_canopus:,} | LMSD_flag={in_lmsd:,} -> {pq_path}",
        flush=True,
    )
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary-dirs", nargs="+", required=True)
    ap.add_argument("--plastchem-dirs", nargs="*", default=[])
    ap.add_argument("--out-dir", default=SIRIUS_DIR)
    args = ap.parse_args()
    parse_summary_dirs(args.summary_dirs, args.plastchem_dirs, args.out_dir)


if __name__ == "__main__":
    main()
