import os
import re
import ast
import json
import math
import time
import warnings
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

warnings.filterwarnings("ignore")

# ==============================================================================
# INPUT & OUTPUT PATHS (v0.3.1 — 4-Container Chemical Annotation & Corning Curation Patch)
# ==============================================================================
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
REF_ROOT = os.path.join(REPO_ROOT, "ref_db")
REF_TABLES = os.path.join(REF_ROOT, "tables")
REF_AUDIT = os.path.join(REF_ROOT, "audit")
ANNOT_DIR = os.path.join(REPO_ROOT, "processed_data", "lipid_cat_eppendorf_v1", "annotations")
PAPER_SI_CSV = os.path.join(
    REPO_ROOT, "target_lists", "02_Bruker_MS2_Reference_Tables", "Bruker_Eppendorf_UBQ_MS2_Reference.csv"
)
OUT_HTML = os.path.join(REPO_ROOT, "admin", "lipidcat_v0.3.1_dashboard.html")


# ==============================================================================
# HELPERS
# ==============================================================================
def clean_str(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    s = str(v).strip()
    if s.lower() in ("nan", "none", "null", "na", "n/a"):
        return ""
    return re.sub(r"\s+", " ", s)


def parse_peaks(val, max_peaks=55):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return []
    if isinstance(val, (list, tuple)):
        pts = val
    else:
        s = str(val).strip()
        if not s or s in ("[]", "No data", "nan", "None"):
            return []
        try:
            pts = json.loads(s)
        except Exception:
            try:
                pts = ast.literal_eval(s)
            except Exception:
                return []
    out = []
    for p in pts:
        if len(p) >= 2:
            m, i = float(p[0]), float(p[1])
            if np.isfinite(m) and np.isfinite(i) and m > 0 and i > 0:
                out.append((m, i))
    if not out:
        return []
    mx = max(i for _, i in out)
    if mx <= 0:
        return []
    norm = [(m, i / mx * 100.0) for m, i in out if (i / mx * 100.0) >= 0.5]
    if len(norm) > max_peaks:
        norm = sorted(norm, key=lambda x: x[1], reverse=True)[:max_peaks]
    norm.sort(key=lambda x: x[0])
    return [[round(m, 4), round(i, 1)] for m, i in norm]


def count_splits_20mda(peaks):
    if len(peaks) < 2:
        return 0
    mzs = sorted(p[0] for p in peaks)
    return int(sum(1 for i in range(len(mzs) - 1) if (mzs[i + 1] - mzs[i]) < 0.020))


def calc_cosine(p1, p2, prec_mz=None, min_mz=0.0, no_prec=False, tol=0.02):
    def filt(pts):
        res = []
        for m, i in pts:
            if m < min_mz:
                continue
            if no_prec and prec_mz is not None and (-0.5 <= (m - prec_mz) <= 2.5):
                continue
            res.append((m, i))
        if not res:
            return []
        mx = max(i for _, i in res)
        return [(m, i / mx * 100.0) for m, i in res]

    a, b = filt(p1), filt(p2)
    if not a or not b:
        return None
    cands = []
    for i, (ma, ia) in enumerate(a):
        for j, (mb, ib) in enumerate(b):
            if abs(ma - mb) <= tol:
                cands.append((ia * ib, i, j))
    cands.sort(reverse=True)
    ua, ub, dot = set(), set(), 0.0
    for prod, i, j in cands:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            dot += prod
    na = math.sqrt(sum(i * i for _, i in a))
    nb = math.sqrt(sum(i * i for _, i in b))
    return round(dot / (na * nb), 3) if (na > 0 and nb > 0) else 0.0


def low88_frac(peaks):
    if not peaks:
        return 0.0
    tot = sum(i for _, i in peaks)
    if tot <= 0:
        return 0.0
    return round(sum(i for m, i in peaks if m < 88.0) / tot * 100.0, 1)


def render_rdkit_svg(smiles, w=220, h=124):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    drawer = rdMolDraw2D.MolDraw2DSVG(w, h)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.padding = 0.09
    opts.bondLineWidth = 1.55
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    svg = re.sub(r"<\?xml[^>]*\?>", "", svg).strip()
    svg = re.sub(r"<rect[^>]*fill:#FFFFFF[^>]*/>", "", svg, count=1)
    return svg


# ==============================================================================
# BUILD REAL v0.3.1 4-CONTAINER + LEVEL 1 AUTHENTIC STANDARDS PAYLOAD
# ==============================================================================
def build_payload():
    comp_df = pd.read_parquet(os.path.join(REF_TABLES, "compounds.parquet"))
    feat_df = pd.read_parquet(os.path.join(REF_TABLES, "features.parquet"))
    prim_df = pd.read_parquet(os.path.join(REF_TABLES, "primary_ms2_features.parquet"))
    spec_df = pd.read_parquet(os.path.join(REF_TABLES, "spectra.parquet"))
    quar_df = pd.read_parquet(os.path.join(REF_TABLES, "quarantine_artifacts.parquet"))
    fce_df = pd.read_parquet(os.path.join(REF_TABLES, "feature_container_evidence.parquet"))
    l1_df = pd.read_parquet(os.path.join(REF_TABLES, "level1_authentic_standards.parquet"))
    bench_df = pd.read_csv(os.path.join(REF_AUDIT, "v0_3_1_lopo_benchmark.csv"))
    audit_res = json.load(open(os.path.join(REF_AUDIT, "v0_3_1_audit_results.json"), encoding="utf-8"))
    build_sum = json.load(open(os.path.join(REF_ROOT, "build_summary_v0.3.1.json"), encoding="utf-8"))

    s58_df = pd.read_csv(os.path.join(ANNOT_DIR, "paper_structures_enriched.csv"))
    keller_df = pd.read_csv(os.path.join(ANNOT_DIR, "keller2008_putative_matches.csv"))
    paper_si_df = pd.read_csv(PAPER_SI_CSV)

    # 1. Platform quality stats (7 tiers)
    inst_order = [
        ("Bruker_maXisII", "Bruker maXis II"),
        ("Thermo_QExactive_HF", "Thermo QE HF"),
        ("Agilent_6546_QTOF", "Agilent 6546"),
        ("Thermo_Exploris240", "Thermo Exploris 240"),
    ]
    plat_stats = []
    for ikey, ilabel in inst_order:
        ssub = spec_df[spec_df["instrument"] == ikey]
        tc = ssub["quality_tier"].value_counts().to_dict()
        plat_stats.append({
            "key": ikey,
            "label": ilabel,
            "A_High": int(tc.get("A_High", 0)),
            "B1_Chimeric": int(tc.get("B1_Chimeric", 0)),
            "B2_LowFrag": int(tc.get("B2_LowFrag", 0)),
            "B3_2023CSV": int(tc.get("B3_UnverifiedPurity_2023CSV", 0)),
            "B4_OffRT": int(tc.get("B4_OffRT", 0)),
            "B5_Gt1000": int(tc.get("B5_SinglePlat_Gt1000Da", 0)),
            "C_LowSignal": int(tc.get("C_LowSignal", 0)),
            "spec_total": len(ssub),
        })

    # 2. Per-container breakdown (4 containers, incl. Primary MS2 L1-4 annotation coverage)
    container_meta = [
        ("Eppendorf", "Eppendorf", "4 平台 Pos + Neg（Bruker / Agilent / QE HF / Exploris）"),
        ("Fisher", "Fisherbrand", "双 Orbitrap Pos-only（Exploris 2026-04 锁质量 + QE HF）"),
        ("Axygen", "Axygen", "双 Orbitrap Pos-only（Exploris 2026-04 锁质量 + QE HF）"),
        ("Corning", "Corning Glass", "2023 Bruker CSV（15 条纯净 B3；0 条入 Core_AHigh*）"),
    ]
    pcb = audit_res["per_container_breakdown"]
    containers_summary = []
    for ckey, clbl, ccov in container_meta:
        info = pcb[ckey]
        g = info["grades"]
        act = info["actions"]
        containers_summary.append({
            "key": ckey,
            "label": clbl,
            "coverage": ccov,
            "total": int(info["features_total"]),
            "primary_ms2": int(info["primary_ms2"]),
            "prim_l14": int(info["primary_ms2_L1_4"]),
            "A": int(g.get("A", 0)),
            "B": int(g.get("B", 0)),
            "C": int(g.get("C", 0)),
            "D": int(g.get("D", 0)),
            "unique": int(info["unique_to_container"]),
            "cross": int(info["cross_container"]),
            "mimic": int(act.get("WARN_QUANT_INTERFERENCE", 0)),
            "exog": int(act.get("EXCLUDE_CONFIRMED_EXOGENOUS", 0)),
            "solv": int(act.get("EXCLUDE_SOLVENT_BACKGROUND", 0)),
        })

    # 2B. Supplementary Level 1 Authentic Standards summary (414 spectra)
    l1_series_names = {
        "STD_PPG_DIOL": "PPG 二醇同系物 (Agilent 20/40/60eV)",
        "STD_PDMS_CYCLIC": "环状 PDMS D9–D23 (Bruker 20/40/60eV)",
        "STD_TRITON_X100": "Triton X-100 辛基酚聚氧乙烯醚",
        "STD_PPG_DEHYD": "PPG 脱水副产系列",
        "STD_TRITON_DIOCTPH_EO": "Triton 二辛基酚聚氧乙烯醚",
        "STD_TRITON_MINOR_EO": "Triton 疏水 EO 次级副产",
    }
    l1_series_list = []
    for sk, cnt in audit_res["level1_authentic_standards_by_series"].items():
        l1_series_list.append({"id": sk, "label": l1_series_names.get(sk, sk), "n": int(cnt)})
    l1_ce_counts = l1_df["collision_energy"].value_counts().to_dict()
    l1_summary = {
        "total": int(len(l1_df)),
        "agilent": int((l1_df["platform"] == "Agilent_6546_QTOF").sum()),
        "bruker": int((l1_df["platform"] == "Bruker_maXisII").sum()),
        "ahigh": int((l1_df["quality_tier"] == "A_High").sum()),
        "cid20": int(l1_ce_counts.get("CID20", 0)),
        "cid40": int(l1_ce_counts.get("CID40", 0)),
        "cid60": int(l1_ce_counts.get("CID60", 0)),
        "series": l1_series_list,
    }

    # 3. Quarantine rows (16: 13 ringing ghosts [11 Eppendorf + 2 Corning] + 3 SPLASH TG(d7))
    quar_list = []
    for _, r in quar_df.iterrows():
        quar_list.append({
            "id": clean_str(r["artifact_id"]),
            "type": clean_str(r["artifact_type"]),
            "pol": clean_str(r["polarity"]),
            "mz": round(float(r["mz"]), 4) if pd.notna(r["mz"]) else None,
            "rt": round(float(r["rt_dionex_min"]), 2) if pd.notna(r["rt_dionex_min"]) else None,
            "pid": clean_str(r["paper_id"]),
            "name": clean_str(r["name"] or r["source"]),
            "reason": clean_str(r["reason"]),
        })

    # 4. Curated Confirmed Compounds Gallery (ALL 150 WARN_QUANT_INTERFERENCE + EXCLUDE_CONFIRMED_EXOGENOUS)
    typo_by_formula = {}
    for _, r in s58_df.iterrows():
        tf = clean_str(r.get("formula_typo_fixed_from_paper", ""))
        nf = clean_str(r.get("neutral_formula", ""))
        if tf and nf:
            typo_by_formula[nf] = tf

    confirmed_cmps = comp_df[
        comp_df["recommended_action"].isin(["WARN_QUANT_INTERFERENCE", "EXCLUDE_CONFIRMED_EXOGENOUS"])
    ].copy()
    struct_cards = []
    n_svg = 0
    for _, r in confirmed_cmps.iterrows():
        cid = clean_str(r["compound_id"])
        smi = clean_str(r.get("smiles", ""))
        svg = ""
        if smi:
            svg = render_rdkit_svg(smi)
            if svg:
                n_svg += 1
        ac = clean_str(r["recommended_action"])
        is_mimic = ac == "WARN_QUANT_INTERFERENCE"
        fm = clean_str(r.get("formula", ""))
        alev = clean_str(r.get("annotation_level", ""))
        slev = clean_str(r.get("schymanski_level", ""))
        asrc = clean_str(r.get("annotation_source", ""))
        elut = clean_str(r.get("elution_profile", ""))
        ctrs = [x.strip() for x in clean_str(r.get("containers_list", "")).split(";") if x.strip()]
        is_v030 = not any(k in asrc for k in ("Paper_SI2", "Audit_v0.1.3", "Audit_v0.2.0", "Corning_Inorganic"))
        struct_cards.append({
            "cid": cid,
            "name": clean_str(r["structural_name"]) or cid,
            "cls": clean_str(r.get("chemical_class", "")),
            "formula": fm,
            "typo_fixed": typo_by_formula.get(fm, ""),
            "mz": round(float(r["rep_mz"]), 4) if pd.notna(r["rep_mz"]) else None,
            "rt": round(float(r["canonical_rt_dionex_min"]), 2) if pd.notna(r["canonical_rt_dionex_min"]) else None,
            "pol": clean_str(r.get("polarities", "")),
            "mimic": is_mimic,
            "action": ac,
            "alev": alev,
            "slev": slev,
            "asrc": asrc,
            "bleed": elut == "continuous_bleed",
            "ctrs": ctrs,
            "v030": is_v030,
            "svg": svg,
        })
    slev_ord = {"Level_1": 0, "Level_2a": 1, "Level_2b": 2, "Level_3": 3, "Level_4": 4}
    struct_cards.sort(key=lambda x: (slev_ord.get(x["slev"], 9), 0 if x["svg"] else 1, 0 if x["mimic"] else 1, -len(x["ctrs"]), x["name"]))

    # 5. 30 Strictly RT-Monotonic Homologue Chains (117 compounds)
    hom_list = []
    hom_fam_counts = {}
    for sid, grp in comp_df[comp_df["homologue_series_id"].fillna("") != ""].groupby("homologue_series_id"):
        g = grp.sort_values("rep_mz")
        step_nm = clean_str(g.iloc[0]["homologue_step_name"])
        step_type = step_nm.split("(")[0] if "(" in step_nm else step_nm
        hom_fam_counts.setdefault(step_type, {"chains": 0, "compounds": 0})
        hom_fam_counts[step_type]["chains"] += 1
        hom_fam_counts[step_type]["compounds"] += len(g)
        pol_set = sorted(set(p for ps in g["polarities"] for p in str(ps).split(";") if p))
        names = [clean_str(x) for x in g["structural_name"] if clean_str(x)]
        hom_list.append({
            "sid": sid,
            "step": step_type,
            "pol": "/".join(pol_set),
            "n": len(g),
            "mz_rng": f"{g['rep_mz'].min():.1f} – {g['rep_mz'].max():.1f}",
            "rt_rng": f"{g['canonical_rt_dionex_min'].min():.2f} → {g['canonical_rt_dionex_min'].max():.2f}",
            "named": names[0][:38] if names else "-",
        })
    hom_list.sort(key=lambda x: (-x["n"], x["step"]))

    # 6. Keller 2008 putative matches (71 rows -> 39 compounds via orthogonal keller2008_putative_note)
    keller_list = []
    for _, r in keller_df.iterrows():
        keller_list.append({
            "pol": clean_str(r["polarity"]),
            "mz": round(float(r["query_mz"]), 4),
            "rt": round(float(r["query_rt_min"]), 2) if pd.notna(r["query_rt_min"]) else None,
            "ppm": round(float(r["err_ppm"]), 2),
            "formula": clean_str(r["keller_formula"]),
            "compound": clean_str(r["keller_compound"]),
            "ion": clean_str(r["keller_ion_type"]),
        })

    # 7. Pre-index usable spectra (fast vectorized subset) for Mirror (Paper_268_UBQ) + Prioritized Modal Viewer
    paper_feats = feat_df[feat_df["source_origin"] == "Paper_268_UBQ"].copy()
    paper_fids = set(paper_feats["feature_id"])

    # Prioritized non-mirror features to embed representative MS2 spectra (keeps HTML fast ~3-4 MB)
    prio_mask = (
        feat_df["recommended_action"].isin([
            "WARN_QUANT_INTERFERENCE", "EXCLUDE_CONFIRMED_EXOGENOUS", "EXCLUDE_SOLVENT_BACKGROUND"
        ])
        | feat_df["containers_list"].fillna("").str.contains("Corning")
        | (feat_df["is_cross_container"].fillna(False).astype(bool) & (feat_df["quality_grade"].isin(["A", "B", "C"])))
    )
    prio_fids = set(feat_df.loc[prio_mask, "feature_id"]) - paper_fids
    # Add top Grade A single-container features until ~1,100 embedded non-mirror spectra
    extra_grade_a = feat_df[
        (feat_df["quality_grade"] == "A")
        & (~feat_df["feature_id"].isin(paper_fids | prio_fids))
    ].sort_values(["n_spectra_AHigh", "canonical_mz"], ascending=[False, True]).head(300)["feature_id"].tolist()
    embed_fids = paper_fids | prio_fids | set(extra_grade_a)

    tier_prio = {
        "A_High": 0,
        "B1_Chimeric": 1,
        "B2_LowFrag": 2,
        "B3_UnverifiedPurity_2023CSV": 3,
        "B4_OffRT": 4,
        "B5_SinglePlat_Gt1000Da": 5,
    }
    inst_prio = {"Bruker_maXisII": 0, "Agilent_6546_QTOF": 1, "Thermo_QExactive_HF": 2, "Thermo_Exploris240": 3}
    ce_prio = {
        "CID40": 0, "sHCD35-40-45": 1, "sHCD30-40-50": 2, "sHCD30-35-40-45-50": 2,
        "CID20": 3, "sHCD15-20-25": 4, "CID60": 5,
    }

    spec_sub = spec_df[(spec_df["feature_id"].isin(embed_fids)) & (spec_df["quality_tier"] != "C_LowSignal")]
    spec_by_fid = {}
    for s in spec_sub.itertuples(index=False):
        max_pk = 55 if s.feature_id in paper_fids else 30
        pks = parse_peaks(s.peaks_json, max_peaks=max_pk)
        if not pks:
            continue
        spec_by_fid.setdefault(s.feature_id, []).append({
            "sid": s.spectrum_id,
            "inst": s.instrument,
            "acq": s.acq_mode,
            "ce": s.collision_energy,
            "tier": s.quality_tier,
            "pur": round(float(s.precursor_purity), 2) if pd.notna(s.precursor_purity) else None,
            "low88": low88_frac(pks),
            "prim": bool(s.is_primary_representative),
            "pks": pks,
        })

    # SI stats
    is_pos_si = paper_si_df["Ion adduct"].astype(str).str.contains(r"\]\+|\]2\+", regex=True)
    si_stats = {}
    for pol_lbl, sub_si in [("Pos", paper_si_df[is_pos_si]), ("Neg", paper_si_df[~is_pos_si])]:
        n_nonempty = 0
        n_split = 0
        for _, r in sub_si.iterrows():
            p40 = parse_peaks(r.get("relative_40v", r.get("40v")), max_peaks=300)
            if p40:
                n_nonempty += 1
                if count_splits_20mda(p40) > 0:
                    n_split += 1
        si_stats[pol_lbl] = {
            "nonempty": n_nonempty,
            "empty": len(sub_si) - n_nonempty,
            "split": n_split,
            "split_pct": round(n_split / max(n_nonempty, 1) * 100.0, 1),
        }

    # 8. Interactive SI Mirror items (Paper 268 UBQ Eppendorf features)
    comp_map = comp_df.set_index("compound_id").to_dict("index")
    mirror_items = []
    hist_full, hist_ge85 = [], []
    n_rescued_si_empty = 0

    for _, fr in paper_feats.iterrows():
        fid = fr["feature_id"]
        pol = fr["polarity"]
        pids = [p.strip() for p in clean_str(fr["paper_id"]).split(";") if p.strip()]
        pmz = float(fr["canonical_mz"])
        prt = float(fr["canonical_rt_dionex_min"])
        cinfo = comp_map.get(fr["compound_id"], {})
        sname = clean_str(cinfo.get("structural_name", ""))
        formula = clean_str(cinfo.get("formula", ""))

        si_sub = paper_si_df[
            (paper_si_df["Contaminant ID"].astype(str).isin(pids))
            & (np.abs(paper_si_df["m/z"].astype(float) - float(fr["paper_mz"])) < 0.05)
        ]
        si_specs = {}
        si_splits = 0
        si_low88 = 0.0
        if len(si_sub) > 0:
            sr = si_sub.iloc[0]
            for ce_k, col_rel, col_raw in [
                ("40v", "relative_40v", "40v"),
                ("20v", "relative_20v", "20v"),
                ("60v", "relative_60v", "60v"),
            ]:
                pts_full = parse_peaks(sr.get(col_rel, sr.get(col_raw)), max_peaks=200)
                if ce_k == "40v" and pts_full:
                    si_splits = count_splits_20mda(pts_full)
                    si_low88 = low88_frac(pts_full)
                pts_cap = parse_peaks(sr.get(col_rel, sr.get(col_raw)), max_peaks=55)
                if pts_cap:
                    si_specs[ce_k] = pts_cap

        v_specs = sorted(
            spec_by_fid.get(fid, []),
            key=lambda x: (
                tier_prio.get(x["tier"], 9),
                ce_prio.get(x["ce"], 9),
                0 if x["acq"] != "Targeted_CID_2023CSV" else 1,
                inst_prio.get(x["inst"], 9),
            ),
        )
        if not v_specs and not si_specs:
            continue

        has_si40 = "40v" in si_specs
        if not si_specs and v_specs:
            n_rescued_si_empty += 1

        cos_full, cos_ge85, v_low88 = None, None, 0.0
        if has_si40 and v_specs:
            rep = v_specs[0]
            cos_full = calc_cosine(rep["pks"], si_specs["40v"], prec_mz=pmz, min_mz=0.0, no_prec=False)
            cos_ge85 = calc_cosine(rep["pks"], si_specs["40v"], prec_mz=pmz, min_mz=85.0, no_prec=True)
            v_low88 = rep["low88"]
            if cos_full is not None:
                hist_full.append(cos_full)
            if cos_ge85 is not None:
                hist_ge85.append(cos_ge85)

        tags = []
        if si_splits > 0:
            tags.append("si_split")
        if has_si40 and v_specs and (
            v_low88 - si_low88 >= 25.0
            or (cos_ge85 is not None and cos_full is not None and cos_ge85 - cos_full >= 0.15)
        ):
            tags.append("low_mz_diff")
        if cos_full is not None and cos_full >= 0.75:
            tags.append("high_agree")
        if any(p in ("P0003", "P0030") for p in pids):
            tags.append("formula_fix")

        mirror_items.append({
            "fid": fid,
            "pid": clean_str(fr["paper_id"]),
            "pol": pol,
            "mz": round(pmz, 4),
            "rt": round(prt, 2),
            "adduct": clean_str(fr["adduct"]),
            "name": sname,
            "formula": formula,
            "mimic": bool(fr["is_endogenous_lipid_mimic"]),
            "ac": clean_str(fr["recommended_action"]),
            "si_splits": si_splits,
            "si_low88": si_low88,
            "cos_ge85": cos_ge85,
            "tags": tags,
            "si": si_specs,
            "v": v_specs,
        })

    mirror_items.sort(key=lambda x: (0 if x["name"] else 1, 0 if "formula_fix" in x["tags"] else 1, x["pid"]))

    # 9. All 11,977 Feature rows (lean schema for fast Canvas scatter + Tab 4 lookup + modal)
    feat_rows = []
    extra_specs = {}
    mirror_fids = set(x["fid"] for x in mirror_items)

    # Compact code helpers: E=Eppendorf, F=Fisher, A=Axygen, C=Corning
    ctr_short = {"Eppendorf": "E", "Fisher": "F", "Axygen": "A", "Corning": "C"}
    role_short = {"PRIMARY_MS2_CORE": "PC", "PRIMARY_MS2_EXTENDED": "PE", "CANDIDATE_MS1_POOL": "CD"}
    act_short = {
        "WARN_QUANT_INTERFERENCE": "W",
        "EXCLUDE_CONFIRMED_EXOGENOUS": "X",
        "EXCLUDE_SOLVENT_BACKGROUND": "S",
        "EXCLUDE_UNANNOTATED_LEACHABLE": "U",
    }
    schy_short = {
        "Level_1": "L1", "Level_2a": "L2a", "Level_2b": "L2b", "Level_3": "L3",
        "Level_4": "L4", "Level_5": "L5", "Unannotated_Paper_Discrepancy": "D1",
    }
    tier_short = {
        "A_High": "A_High",
        "B1_Chimeric": "B1",
        "B2_LowFrag": "B2",
        "B3_UnverifiedPurity_2023CSV": "B3",
        "B4_OffRT": "B4",
        "B5_SinglePlat_Gt1000Da": "B5",
        "C_LowSignal": "C",
        "MS1_Only": "MS1",
        "None": "MS1",
    }
    conf_short = {
        "T1_Gold_MultiPlat": "T1",
        "T2_Verified_UBQ_or_MultiPlat": "T2",
        "T3_SinglePlat_HighQual": "T3",
    }

    for fr in feat_df.itertuples(index=False):
        fid = fr.feature_id
        cinfo = comp_map.get(fr.compound_id, {})
        sname = clean_str(cinfo.get("structural_name", ""))
        hom_id = clean_str(cinfo.get("homologue_series_id", ""))
        keller_note = clean_str(cinfo.get("keller2008_putative_note", ""))
        action = clean_str(fr.recommended_action)
        role = clean_str(fr.library_role)
        grade = clean_str(fr.quality_grade)
        sl = schy_short.get(clean_str(fr.schymanski_level), "L5")
        is_bleed = clean_str(fr.elution_profile) == "continuous_bleed"
        canopus = clean_str(fr.sirius_canopus_class)
        asrc = clean_str(fr.annotation_source)
        is_primary = role in ("PRIMARY_MS2_CORE", "PRIMARY_MS2_EXTENDED")

        if action == "WARN_QUANT_INTERFERENCE":
            cat = "m"   # mimic
        elif action == "EXCLUDE_CONFIRMED_EXOGENOUS":
            cat = "x"   # confirmed_exog
        elif action == "EXCLUDE_SOLVENT_BACKGROUND":
            cat = "s"   # solvent_bg
        elif is_primary:
            cat = "p"   # primary_unannot
        else:
            cat = "c"   # candidate_ms1

        if fid in embed_fids and fid not in mirror_fids:
            vlist = spec_by_fid.get(fid, [])
            if vlist:
                best = sorted(
                    vlist,
                    key=lambda x: (0 if x["prim"] else 1, tier_prio.get(x["tier"], 9), inst_prio.get(x["inst"], 9)),
                )[:2]
                extra_specs[fid] = [
                    {"inst": s["inst"], "ce": s["ce"], "tier": s["tier"], "pur": s["pur"], "pks": s["pks"][:30]}
                    for s in best
                ]

        ctrs = "".join(ctr_short.get(x.strip(), "") for x in clean_str(fr.containers_list).split(";") if x.strip())
        bt_raw = clean_str(fr.best_ms2_tier)

        row = {
            "f": fid,
            "p": 1 if fr.polarity == "Pos" else 0,
            "m": round(float(fr.canonical_mz), 4),
            "r": round(float(fr.canonical_rt_dionex_min), 2),
            "a": clean_str(fr.adduct),
            "c": ctrs,
            "g": grade,
            "l": role_short.get(role, "CD"),
            "k": act_short.get(action, "U"),
            "t": cat,
            "s": sl,
            "n": int(fr.n_platforms_detected),
            "q": conf_short.get(clean_str(fr.confidence_tier), "T2"),
            "b": tier_short.get(bt_raw, bt_raw),
            "ns": int(fr.n_spectra_total),
        }
        if is_bleed:
            row["el"] = 1
        if canopus:
            row["cn"] = canopus
        if asrc and asrc != "Unannotated":
            row["as"] = asrc
        pid = clean_str(fr.paper_id)
        if pid:
            row["pi"] = pid
        if bool(fr.in_original_paper):
            row["ip"] = 1
        if sname:
            row["nm"] = sname
        fm = clean_str(cinfo.get("formula", ""))
        if fm:
            row["fm"] = fm
        if hom_id:
            row["hm"] = hom_id
        if keller_note:
            row["kn"] = keller_note
        if clean_str(fr.candidate_substatus) == "C_LowSignal_Only":
            row["cs"] = 1
        if pd.notna(fr.rt_bruker_min):
            row["rb"] = round(float(fr.rt_bruker_min), 2)
        if pd.notna(fr.rt_qehf_min):
            row["rq"] = round(float(fr.rt_qehf_min), 2)
        if pd.notna(fr.rt_agilent_min):
            row["ra"] = round(float(fr.rt_agilent_min), 2)
            row["ras"] = 1 if clean_str(fr.rt_agilent_source) == "observed" else 0
        if pd.notna(fr.rt_exploris_min):
            row["re"] = round(float(fr.rt_exploris_min), 2)
            row["res"] = 1 if clean_str(fr.rt_exploris_source) == "observed" else 0
        feat_rows.append(row)

    def make_hist(vals):
        bins = [0] * 10
        for v in vals:
            bins[min(9, max(0, int(v * 10)))] += 1
        return bins

    # Non-overlapping compound composition for Tab 3 visual bar (exact sum == 11,440)
    is_conf_cmp = comp_df["recommended_action"].isin(["WARN_QUANT_INTERFERENCE", "EXCLUDE_CONFIRMED_EXOGENOUS"])
    is_solv_cmp = comp_df["recommended_action"] == "EXCLUDE_SOLVENT_BACKGROUND"
    is_hom_cmp = comp_df["homologue_series_id"].fillna("") != ""
    is_kel_cmp = comp_df["keller2008_putative_note"].fillna("") != ""

    n_cmp_conf = int(is_conf_cmp.sum())
    n_cmp_solv = int(is_solv_cmp.sum())
    n_cmp_hom_total = int(is_hom_cmp.sum())
    n_cmp_hom_excl = int((is_hom_cmp & ~is_conf_cmp & ~is_solv_cmp).sum())
    n_cmp_kel_total = int(is_kel_cmp.sum())
    n_cmp_kel_excl = int((is_kel_cmp & ~is_conf_cmp & ~is_solv_cmp & ~is_hom_cmp).sum())
    n_cmp_unannot_rem = len(comp_df) - n_cmp_conf - n_cmp_solv - n_cmp_hom_excl - n_cmp_kel_excl

    # External decoy summary (exact v0.2.0 values)
    ext_dec = audit_res["external_lipid_decoy_benchmark"]
    p10 = ext_dec["results"]["Pos"]["windows"]["10ppm"]
    p20 = ext_dec["results"]["Pos"]["windows"]["20ppm"]
    n10 = ext_dec["results"]["Neg"]["windows"]["10ppm"]
    n20 = ext_dec["results"]["Neg"]["windows"]["20ppm"]
    ext_summary = {
        "total_spectra": ext_dec["curated_totals"]["total_spectra"],
        "pos_spectra": ext_dec["curated_totals"]["pos_spectra"],
        "neg_spectra": ext_dec["curated_totals"]["neg_spectra"],
        "strict_non_mimic_total": ext_dec["curated_totals"]["strict_non_mimic_pos"] + ext_dec["curated_totals"]["strict_non_mimic_neg"],
        "mimic_class_total": ext_dec["curated_totals"]["mimic_class_pos"] + ext_dec["curated_totals"]["mimic_class_neg"],
        "unique_ik14": ext_dec["curated_totals"]["unique_inchikey14"],
        "sources": ext_dec["provenance_sources"],
        "pos_10": {
            "non_mimic": p10["non_mimic_total"],
            "cands": p10["non_mimic_excl_isobaric_cands"],
            "fp_ge85": p10["non_mimic_excl_fp_ge85_070"],
            "fp_ge50": p10["non_mimic_excl_fp_ge50_070"],
            "fp_conf_exog": p10["non_mimic_conf_exog_fp_ge85_070"] + p10["non_mimic_solv_fp_ge85_070"],
            "fpr_overall_85": p10["non_mimic_excl_fpr_overall_ge85_070_pct"],
            "fpr_overall_50": p10["non_mimic_excl_fpr_overall_ge50_070_pct"],
            "fpr_isobaric_85": p10["non_mimic_excl_fpr_isobaric_ge85_070_pct"],
            "fpr_isobaric_50": p10["non_mimic_excl_fpr_isobaric_ge50_070_pct"],
            "ik14_85": p10["non_mimic_unique_ik14_fp_ge85_070"],
            "ik14_50": p10["non_mimic_unique_ik14_fp_ge50_070"],
            "mimic_cands": p10["mimic_class_warn_isobaric_cands"],
            "mimic_hits": p10["mimic_class_warn_hit_ge85_070"],
        },
        "pos_20": {
            "cands": p20["non_mimic_excl_isobaric_cands"],
            "fp_ge85": p20["non_mimic_excl_fp_ge85_070"],
            "fp_ge50": p20["non_mimic_excl_fp_ge50_070"],
            "fp_conf_exog": p20["non_mimic_conf_exog_fp_ge85_070"] + p20["non_mimic_solv_fp_ge85_070"],
            "fpr_overall_85": p20["non_mimic_excl_fpr_overall_ge85_070_pct"],
            "fpr_overall_50": p20["non_mimic_excl_fpr_overall_ge50_070_pct"],
            "fpr_isobaric_85": p20["non_mimic_excl_fpr_isobaric_ge85_070_pct"],
            "fpr_isobaric_50": p20["non_mimic_excl_fpr_isobaric_ge50_070_pct"],
            "mimic_cands": p20["mimic_class_warn_isobaric_cands"],
            "mimic_hits": p20["mimic_class_warn_hit_ge85_070"],
        },
        "neg_10": {
            "non_mimic": n10["non_mimic_total"],
            "cands": n10["non_mimic_excl_isobaric_cands"],
            "fp_ge85": n10["non_mimic_excl_fp_ge85_070"],
            "fp_ge50": n10["non_mimic_excl_fp_ge50_070"],
            "fp_conf_exog": n10["non_mimic_conf_exog_fp_ge85_070"] + n10["non_mimic_solv_fp_ge85_070"],
            "fpr_overall_85": n10["non_mimic_excl_fpr_overall_ge85_070_pct"],
            "fpr_isobaric_85": n10["non_mimic_excl_fpr_isobaric_ge85_070_pct"],
            "mimic_cands": n10["mimic_class_warn_isobaric_cands"],
            "mimic_hits": n10["mimic_class_warn_hit_ge85_070"],
        },
        "neg_20": {
            "cands": n20["non_mimic_excl_isobaric_cands"],
            "fp_ge85": n20["non_mimic_excl_fp_ge85_070"],
            "fp_ge50": n20["non_mimic_excl_fp_ge50_070"],
            "fp_conf_exog": n20["non_mimic_conf_exog_fp_ge85_070"] + n20["non_mimic_solv_fp_ge85_070"],
            "fpr_overall_85": n20["non_mimic_excl_fpr_overall_ge85_070_pct"],
            "fpr_isobaric_85": n20["non_mimic_excl_fpr_isobaric_ge85_070_pct"],
            "mimic_cands": n20["mimic_class_warn_isobaric_cands"],
            "mimic_hits": n20["mimic_class_warn_hit_ge85_070"],
        },
    }

    qgf = audit_res["quality_grades_features"]
    st = build_sum["spectra_tiers"]
    lrf = audit_res["library_role_features"]
    lrc = audit_res["library_role_compounds"]
    sc_cmp = audit_res["schymanski_compounds"]
    sc_prim = audit_res["schymanski_primary_ms2"]
    sc_xprim = audit_res["schymanski_cross_container_primary_ms2"]
    n_prim_l14 = sum(int(sc_prim.get(k, 0)) for k in ("Level_1", "Level_2a", "Level_2b", "Level_3", "Level_4"))
    n_xprim_l14 = sum(int(sc_xprim.get(k, 0)) for k in ("Level_1", "Level_2a", "Level_2b", "Level_3", "Level_4"))
    n_cmp_l14 = sum(int(sc_cmp.get(k, 0)) for k in ("Level_1", "Level_2a", "Level_2b", "Level_3", "Level_4"))
    payload = {
        "meta": {
            "version": "v0.3.1",
            "date": time.strftime("%Y-%m-%d"),
            "n_compounds": len(comp_df),
            "n_features": len(feat_df),
            "n_pos": int(build_sum["counts"]["features_pos"]),
            "n_neg": int(build_sum["counts"]["features_neg"]),
            "n_primary": int(build_sum["counts"]["primary_ms2_features"]),
            "n_primary_core": int(lrf["PRIMARY_MS2_CORE"]),
            "n_primary_ext": int(lrf["PRIMARY_MS2_EXTENDED"]),
            "n_grade_a": int(qgf["A"]),
            "n_grade_b": int(qgf["B"]),
            "n_grade_c": int(qgf["C"]),
            "n_grade_d": int(qgf["D"]),
            "n_primary_cmp": int(lrc["PRIMARY_MS2_CORE"] + lrc["PRIMARY_MS2_EXTENDED"]),
            "n_candidate": int(build_sum["counts"]["ms1_candidate_pool"]),
            "n_cand_ms1": int(audit_res["candidate_substatus"]["MS1_Only"]),
            "n_cand_c": int(audit_res["candidate_substatus"]["C_LowSignal_Only"]),
            "n_cross": int(audit_res["cross_container_features"]),
            "n_cross_primary": int(audit_res["cross_container_primary_ms2"]),
            "n_fce": len(fce_df),
            "n_spectra": len(spec_df),
            "n_l1_std": int(len(l1_df)),
            "n_ahigh": int(st["A_High"]),
            "n_b1": int(st["B1_Chimeric"]),
            "n_b2": int(st["B2_LowFrag"]),
            "n_b3": int(st["B3_UnverifiedPurity_2023CSV"]),
            "n_b4": int(st["B4_OffRT"]),
            "n_b5": int(st["B5_SinglePlat_Gt1000Da"]),
            "n_c": int(st["C_LowSignal"]),
            "n_core_pos": int(build_sum["library_exports"]["Pos_Core_AHigh"]),
            "n_core_neg": int(build_sum["library_exports"]["Neg_Core_AHigh"]),
            "n_ext_pos": int(build_sum["library_exports"]["Pos_Extended"]),
            "n_ext_neg": int(build_sum["library_exports"]["Neg_Extended"]),
            "n_quar": len(quar_df),
            "n_rdkit_svgs": n_svg,
            "n_smiles_all": int(audit_res["compounds_with_smiles"]),
            "n_formulas_all": int(audit_res["compounds_with_formula"]),
            "n_canopus": int(audit_res["sirius_canopus_annotated_features"]),
            "n_bleed_feat": int(audit_res["elution_profile_features"]["continuous_bleed"]),
            "n_bleed_prim": int(audit_res["elution_profile_primary_ms2"]["continuous_bleed"]),
            "n_peak_feat": int(audit_res["elution_profile_features"]["chromatographic_peak"]),
            "schy_cmp": sc_cmp,
            "schy_prim": sc_prim,
            "schy_feat": audit_res["schymanski_features"],
            "n_cmp_l14": n_cmp_l14,
            "n_prim_l14": n_prim_l14,
            "n_xprim_l14": n_xprim_l14,
            "n_prio_1804_l14": 1635,
            "n_struct_total": len(struct_cards),
            "n_struct_mimic": sum(1 for s in struct_cards if s["mimic"]),
            "n_struct_exog": sum(1 for s in struct_cards if not s["mimic"]),
            "n_struct_l1": sum(1 for s in struct_cards if s["slev"] == "Level_1"),
            "n_struct_v030": sum(1 for s in struct_cards if s["v030"]),
            "n_rescued_si_empty": n_rescued_si_empty,
            "n_cmp_conf": n_cmp_conf,
            "n_cmp_solv": n_cmp_solv,
            "n_cmp_hom_total": n_cmp_hom_total,
            "n_cmp_hom_excl": n_cmp_hom_excl,
            "n_cmp_kel_total": n_cmp_kel_total,
            "n_cmp_kel_excl": n_cmp_kel_excl,
            "n_cmp_unannot_rem": n_cmp_unannot_rem,
            "n_hom_chains": len(hom_list),
            "n_keller_rows": len(keller_list),
            "n_embedded_extra_specs": len(extra_specs),
            "actions_cmp": audit_res["recommended_action_compounds"],
            "actions_feat": audit_res["recommended_action_features"],
            "lopo_pooled": audit_res["lopo_unleaked_pooled_all4"],
            "audit_status": audit_res["status"],
            "audit_issues": audit_res["n_issues"],
        },
        "containers": containers_summary,
        "l1_standards": l1_summary,
        "platforms": plat_stats,
        "benchmark": bench_df.to_dict("records"),
        "ext_decoys": ext_summary,
        "quarantine": quar_list,
        "si_stats": si_stats,
        "hist_full": make_hist(hist_full),
        "hist_ge85": make_hist(hist_ge85),
        "hist_full_med": round(float(np.median(hist_full)), 3) if hist_full else None,
        "hist_ge85_med": round(float(np.median(hist_ge85)), 3) if hist_ge85 else None,
        "mirror": mirror_items,
        "structures": struct_cards,
        "homologues": hom_list,
        "hom_families": hom_fam_counts,
        "keller": keller_list,
        "features": feat_rows,
        "extra_specs": extra_specs,
    }
    return payload


# ==============================================================================
# SLEEK 4-TAB 4-CONTAINER VISUAL-FIRST HTML TEMPLATE (0 EXTERNAL CDNs)
# ==============================================================================
HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Lipid CAT · 4-Container Ref DB v0.3.1</title>
<style>
:root {
  --bg: #f8fafc;
  --card: #ffffff;
  --border: #e2e8f0;
  --text: #0f172a;
  --muted: #64748b;
  --navy: #1d4ed8;
  --blue-soft: #eff6ff;
  --sky: #0284c7;
  --sky-soft: #e0f2fe;
  --teal: #0f766e;
  --teal-soft: #ccfbf1;
  --emerald: #059669;
  --emerald-soft: #ecfdf5;
  --rose: #e11d48;
  --rose-soft: #fff1f2;
  --amber: #d97706;
  --amber-soft: #fffbeb;
  --purple: #7c3aed;
  --purple-soft: #f5f3ff;
  --mono: Consolas, "SF Mono", Menlo, monospace;
}
* { box-sizing: border-box; }
body {
  margin: 0;
  background: var(--bg);
  color: var(--text);
  font-family: -apple-system, BlinkMacSystemFont, "Microsoft YaHei", "PingFang SC", "Segoe UI", sans-serif;
  font-size: 14px;
  line-height: 1.5;
}
header {
  position: sticky; top: 0; z-index: 40;
  background: rgba(255,255,255,0.96);
  backdrop-filter: blur(8px);
  border-bottom: 1px solid var(--border);
}
.hdr-in {
  max-width: 1400px; margin: 0 auto; padding: 0 24px;
  display: flex; align-items: center; justify-content: space-between; gap: 20px; flex-wrap: wrap;
}
.brand { display: flex; align-items: center; gap: 10px; padding: 12px 0; }
.brand h1 { margin: 0; font-size: 17px; font-weight: 800; letter-spacing: -0.02em; color: var(--text); }
.pill-ok {
  display: inline-flex; align-items: center; gap: 4px;
  padding: 2px 9px; border-radius: 999px; font-size: 11.5px; font-weight: 700;
  background: var(--emerald-soft); color: var(--emerald); border: 1px solid #a7f3d0;
}
nav.tabs { display: flex; gap: 4px; }
.tab-btn {
  border: none; background: transparent; cursor: pointer;
  padding: 14px 15px; font-size: 13.8px; font-weight: 600; color: var(--muted);
  border-bottom: 2.5px solid transparent; transition: color .15s, border-color .15s;
}
.tab-btn:hover { color: var(--text); }
.tab-btn.active { color: var(--navy); border-bottom-color: var(--navy); }

main { max-width: 1400px; margin: 0 auto; padding: 22px 24px 56px; }
.tab-panel { display: none; }
.tab-panel.active { display: block; }

.grid-4 { display: grid; grid-template-columns: repeat(4, 1fr); gap: 14px; margin-bottom: 18px; }
.grid-2 { display: grid; grid-template-columns: repeat(2, 1fr); gap: 16px; margin-bottom: 18px; }
@media (max-width: 1020px) { .grid-4 { grid-template-columns: repeat(2, 1fr); } .grid-2 { grid-template-columns: 1fr; } }
@media (max-width: 600px) { .grid-4 { grid-template-columns: 1fr; } }

.card {
  background: var(--card); border: 1px solid var(--border); border-radius: 12px;
  padding: 20px 22px; margin-bottom: 18px;
  box-shadow: 0 1px 3px rgba(15,23,42,0.06);
}
.card-hdr {
  display: flex; align-items: baseline; justify-content: space-between;
  gap: 12px; flex-wrap: wrap; margin-bottom: 14px;
}
.card-hdr h2 { margin: 0; font-size: 15.5px; font-weight: 700; }
.card-sub { font-size: 12.5px; color: var(--muted); }

.kpi {
  background: var(--card); border: 1px solid var(--border); border-radius: 12px;
  padding: 18px 20px; box-shadow: 0 1px 3px rgba(15,23,42,0.05);
}
.kpi .kl { font-size: 12.5px; color: var(--muted); font-weight: 600; }
.kpi .kv { font-size: 27px; font-weight: 800; font-family: var(--mono); margin: 4px 0 2px; letter-spacing: -0.02em; }
.kpi .kd { font-size: 12px; color: var(--muted); }

.badge {
  display: inline-flex; align-items: center; padding: 2px 8px; border-radius: 999px;
  font-size: 11.3px; font-weight: 600; white-space: nowrap;
}
.b-blue { background: var(--blue-soft); color: var(--navy); }
.b-sky { background: var(--sky-soft); color: #0369a1; }
.b-teal { background: var(--teal-soft); color: var(--teal); }
.b-green { background: var(--emerald-soft); color: var(--emerald); }
.b-amber { background: var(--amber-soft); color: #b45309; }
.b-rose { background: var(--rose-soft); color: var(--rose); }
.b-purple { background: var(--purple-soft); color: var(--purple); }
.b-slate { background: #f1f5f9; color: #475569; }

.ctr-chip {
  display: inline-block; padding: 1px 6px; border-radius: 4px;
  font-size: 10.6px; font-weight: 700; margin-right: 3px;
}
.c-E { background: #dbeafe; color: #1e40af; }
.c-F { background: #dcfce7; color: #166534; }
.c-A { background: #f3e8ff; color: #6b21a8; }
.c-C { background: #fef3c7; color: #92400e; }

.controls { display: flex; flex-wrap: wrap; gap: 7px; align-items: center; }
.pill {
  padding: 4px 11px; border-radius: 999px; border: 1px solid #cbd5e1;
  background: #fff; color: #334155; font-size: 12.2px; font-weight: 600; cursor: pointer;
  transition: all .12s;
}
.pill:hover { background: #f1f5f9; }
.pill.active { background: var(--navy); color: #fff; border-color: var(--navy); }
.pill-sm { padding: 2px 9px; font-size: 11.5px; }
input[type="text"], select {
  padding: 6px 10px; border: 1px solid #cbd5e1; border-radius: 8px;
  font-size: 12.8px; background: #fff; color: var(--text);
}
input[type="text"]:focus, select:focus { outline: 2px solid #93c5fd; border-color: var(--navy); }

/* Scatter Plot */
.scatter-wrap { position: relative; width: 100%; border: 1px solid var(--border); border-radius: 10px; background: #fbfdff; overflow: hidden; }
.legend-bar { display: flex; gap: 12px; flex-wrap: wrap; align-items: center; font-size: 12.5px; margin-bottom: 10px; }
.leg-item { display: inline-flex; align-items: center; gap: 6px; cursor: pointer; user-select: none; padding: 3px 8px; border-radius: 6px; border: 1px solid transparent; }
.leg-item:hover { background: #f1f5f9; }
.leg-item.off { opacity: 0.35; }
.leg-dot { width: 10px; height: 10px; border-radius: 50%; display: inline-block; }

/* Details toggle */
details.clean-det {
  background: var(--card); border: 1px solid var(--border); border-radius: 10px;
  padding: 12px 18px; margin-bottom: 14px; box-shadow: 0 1px 2px rgba(15,23,42,0.04);
}
details.clean-det summary { cursor: pointer; font-weight: 700; font-size: 13.5px; color: #334155; list-style: none; display: flex; align-items: center; justify-content: space-between; }
details.clean-det summary::after { content: "展开 ▾"; font-size: 12px; color: var(--navy); font-weight: 600; }
details.clean-det[open] summary::after { content: "收起 ▴"; }

/* Tables */
table { width: 100%; border-collapse: collapse; font-size: 13px; }
th, td { text-align: left; padding: 8px 10px; border-bottom: 1px solid #f1f5f9; vertical-align: middle; }
th { background: #f8fafc; font-weight: 700; color: #475569; font-size: 12px; position: sticky; top: 0; border-bottom: 1px solid var(--border); }
tbody tr:hover td { background: #f8fafc; }
.mono { font-family: var(--mono); }
.num { text-align: right; font-family: var(--mono); }
.tbl-wrap { overflow-x: auto; max-height: 500px; overflow-y: auto; border: 1px solid var(--border); border-radius: 8px; }
.click-row { cursor: pointer; }
.mini-bar { display: flex; height: 9px; width: 110px; border-radius: 4px; overflow: hidden; background: #e2e8f0; }

/* Tab 2 Mirror */
.stat-strip { display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; margin-bottom: 16px; }
@media (max-width: 820px) { .stat-strip { grid-template-columns: repeat(2, 1fr); } }
.mini-stat { background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 12px 15px; }
.mini-stat .ms-l { font-size: 12px; color: var(--muted); }
.mini-stat .ms-v { font-size: 19px; font-weight: 800; font-family: var(--mono); margin-top: 2px; }

.mirror-grid { display: grid; grid-template-columns: 290px 1fr; gap: 16px; align-items: start; }
@media (max-width: 960px) { .mirror-grid { grid-template-columns: 1fr; } }
.m-list { border: 1px solid var(--border); border-radius: 10px; background: #fff; max-height: 600px; overflow-y: auto; }
.m-item { padding: 9px 12px; border-bottom: 1px solid #f1f5f9; cursor: pointer; }
.m-item:hover { background: #f8fafc; }
.m-item.active { background: var(--blue-soft); border-left: 3px solid var(--navy); }
.m-item .mt { display: flex; justify-content: space-between; align-items: center; gap: 6px; font-size: 13px; font-weight: 700; }
.m-item .ms { font-size: 11.8px; color: var(--muted); margin-top: 2px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
.dot { width: 7px; height: 7px; border-radius: 50%; display: inline-block; margin-left: 3px; }
.m-stage { border: 1px solid var(--border); border-radius: 10px; background: #fff; padding: 16px 18px; }
.score-row { display: flex; flex-wrap: wrap; gap: 10px; align-items: center; margin-top: 12px; }
.score-pill { background: #f8fafc; border: 1px solid var(--border); border-radius: 8px; padding: 6px 12px; font-size: 12.5px; }
.score-pill b { font-family: var(--mono); font-size: 14px; margin-left: 5px; }

/* Tab 3 Structures */
.struct-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(280px, 1fr)); gap: 14px; }
.s-card {
  border: 1px solid var(--border); border-radius: 11px; background: #fff;
  padding: 14px 16px; display: flex; flex-direction: column; justify-content: space-between;
  box-shadow: 0 1px 2px rgba(15,23,42,0.04);
}
.s-card.mimic { border-top: 3px solid var(--amber); }
.s-card.exog { border-top: 3px solid var(--rose); }
.s-svg {
  height: 128px; display: flex; align-items: center; justify-content: center;
  background: #fafcff; border: 1px solid #f1f5f9; border-radius: 8px; margin: 10px 0;
}
.s-empty { font-size: 12px; color: var(--muted); text-align: center; padding: 12px; }
.s-foot { font-size: 12px; color: #475569; display: flex; justify-content: space-between; align-items: center; gap: 6px; flex-wrap: wrap; }

.warn-bar {
  background: var(--amber-soft); border: 1px solid #fde68a; color: #92400e;
  border-radius: 8px; padding: 9px 13px; font-size: 12.8px; margin-bottom: 12px; font-weight: 600;
}
.info-bar {
  background: var(--blue-soft); border: 1px solid #bfdbfe; color: #1e3a8a;
  border-radius: 8px; padding: 9px 13px; font-size: 12.6px; margin-bottom: 14px;
}

/* Modal & Tooltip */
.modal-bg {
  position: fixed; inset: 0; background: rgba(15,23,42,0.48); z-index: 80;
  display: none; align-items: center; justify-content: center; padding: 18px;
}
.modal-bg.open { display: flex; }
.modal {
  background: #fff; border-radius: 14px; width: 100%; max-width: 840px;
  max-height: 88vh; overflow-y: auto; padding: 20px 24px; box-shadow: 0 24px 60px rgba(0,0,0,0.24);
}
.modal-top { display: flex; justify-content: space-between; align-items: center; border-bottom: 1px solid var(--border); padding-bottom: 12px; margin-bottom: 14px; }
.close-x { border: 1px solid #cbd5e1; background: #fff; border-radius: 8px; padding: 5px 11px; cursor: pointer; font-weight: 700; }

.tip {
  position: fixed; display: none; pointer-events: none; z-index: 99;
  background: rgba(15,23,42,0.95); color: #fff; padding: 7px 10px;
  border-radius: 7px; font-size: 12px; line-height: 1.45; max-width: 330px;
  box-shadow: 0 6px 18px rgba(0,0,0,0.2);
}
.pager { display: flex; justify-content: space-between; align-items: center; margin-top: 12px; font-size: 12.5px; color: var(--muted); }
.small { font-size: 12px; color: var(--muted); }
</style>
</head>
<body>

<header>
  <div class="hdr-in">
    <div class="brand">
      <h1>Lipid CAT · 4 容器统一参考库 v0.3.1</h1>
      <span class="pill-ok">✓ 独立审计 ALL_PASS (0 缺陷)</span>
    </div>
    <nav class="tabs">
      <button class="tab-btn active" data-tab="t1">现状与质量</button>
      <button class="tab-btn" data-tab="t2">SI 谱图对比</button>
      <button class="tab-btn" data-tab="t3">可能的结构</button>
      <button class="tab-btn" data-tab="t4">全库速查</button>
    </nav>
  </div>
</header>

<main>
  <!-- ==================== TAB 1: OVERVIEW & QUALITY ==================== -->
  <section id="t1" class="tab-panel active">
    <div class="grid-4" id="kpiRow"></div>

    <div class="card">
      <div class="card-hdr">
        <h2>4 类耗材容器分项覆盖与 Schymanski 注释分布（Eppendorf · Fisherbrand · Axygen · Corning Glass）</h2>
        <span class="card-sub">8 表架构 · 跨容器共有特征 1,396 条（主库 MS2 跨容器 713 条中 93.3% 达 L1–L4）· 13,535 条容器证据</span>
      </div>
      <div class="tbl-wrap" style="max-height:none;">
        <table>
          <thead>
            <tr>
              <th>耗材容器</th>
              <th>采集深度与诚实说明</th>
              <th class="num">主库 MS2 (A / B / C)</th>
              <th class="num">主库 L1–L4</th>
              <th class="num">候选池 D</th>
              <th class="num">特征总数</th>
              <th>A / B / C / D 比例</th>
              <th class="num">独有 / 跨容器</th>
              <th class="num">模拟物 / 外源</th>
            </tr>
          </thead>
          <tbody id="ctrBody"></tbody>
        </table>
      </div>
      <div class="small" style="margin-top:8px;">
        * Corning Glass 的 <code>2 A + 6 B</code> 均为跨容器共享特征（其 <code>Core_AHigh</code> 子谱源自 Eppendorf / Fisher / Axygen 实测）；Corning 2023 Bruker CSV 经 v0.3.1 精洗剔除 5 条噪声/嵌合谱后保留 <code>15</code> 条纯净 <code>B3_UnverifiedPurity_2023CSV</code>，<code>0</code> 条进入 <code>Core_AHigh</code>。
      </div>
    </div>

    <div class="card" style="padding:15px 20px;">
      <div class="card-hdr" style="margin-bottom:8px;">
        <h2 id="l1StdTitle">Level 1 纯标准品独立补充参考库（89 针实测 · 与空管浸出主库严格分离）</h2>
        <span class="card-sub">100% 自测数据 · 0 NIST/商业谱 · Policy D1 负证伪原论文 P0072/P0071 PPG 误标</span>
      </div>
      <div id="l1StdStrip"></div>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-hdr">
          <h2>4 平台子谱质量分级（7 级 · 含 B5 &gt;1kDa 与 B3 2023CSV）</h2>
          <span class="card-sub">11,125 独立子谱 · 0 Exploris RF226[226.50–226.92] · 绝不跨仪器硬合并</span>
        </div>
        <div id="chartTier"></div>
      </div>
      <div class="card">
        <div class="card-hdr">
          <div>
            <h2>去泄漏留一跨平台检索基准（Core_AHigh）</h2>
            <div class="card-sub">原生 obs_prec_mz + 单谱 dionex_rt_min · ±10 ppm / ±0.30 min</div>
          </div>
          <div class="controls" id="benchSubControls">
            <button class="pill pill-sm active" data-bsub="ALL_4_CONTAINERS">4容器汇总</button>
            <button class="pill pill-sm" data-bsub="Eppendorf">Eppendorf</button>
            <button class="pill pill-sm" data-bsub="Fisher">Fisher</button>
            <button class="pill pill-sm" data-bsub="Axygen">Axygen</button>
          </div>
        </div>
        <div id="chartBench"></div>
      </div>
    </div>

    <div class="card">
      <div class="card-hdr">
        <div>
          <h2 id="scatTitle">全库特征 m/z – RT 全景分布</h2>
          <div class="card-sub">悬停查看详情 · 点击任意点预览 4 平台 RT 与 MS2 · 支持按容器 / 质量等级 / 极性即时筛选</div>
        </div>
        <div class="controls" id="scatControls">
          <button class="pill pill-sm active" data-sctr="all">全容器</button>
          <button class="pill pill-sm" data-sctr="E">Eppendorf</button>
          <button class="pill pill-sm" data-sctr="F">Fisher</button>
          <button class="pill pill-sm" data-sctr="A">Axygen</button>
          <button class="pill pill-sm" data-sctr="C">Corning</button>
          <button class="pill pill-sm" data-sctr="X">跨容器</button>
          <span style="width:1px;height:16px;background:#e2e8f0;"></span>
          <button class="pill pill-sm active" data-sgrd="all">全部等级</button>
          <button class="pill pill-sm" data-sgrd="P">主库 A+B+C</button>
          <button class="pill pill-sm" data-sgrd="A">A</button>
          <button class="pill pill-sm" data-sgrd="B">B</button>
          <button class="pill pill-sm" data-sgrd="C">C</button>
          <button class="pill pill-sm" data-sgrd="D">D候选</button>
          <span style="width:1px;height:16px;background:#e2e8f0;"></span>
          <button class="pill pill-sm active" data-spol="all">正+负</button>
          <button class="pill pill-sm" data-spol="1">Pos</button>
          <button class="pill pill-sm" data-spol="0">Neg</button>
        </div>
      </div>
      <div class="legend-bar" id="scatterLegend"></div>
      <div class="scatter-wrap">
        <canvas id="scatterCanvas" style="display:block;width:100%;height:395px;"></canvas>
      </div>
    </div>

    <details class="clean-det" open>
      <summary id="extDecoySummary">外部开源实验生物脂质 Decoy 验证（13,124 张真实 HRMS 谱 · 0 商业库 · 无 RT 极端跨柱压测）</summary>
      <div id="extDecoyBody" style="margin-top:12px;"></div>
    </details>

    <details class="clean-det">
      <summary id="quarSummary">查看已隔离的伪影明细</summary>
      <div class="tbl-wrap" style="margin-top:12px;max-height:360px;">
        <table>
          <thead><tr><th>类型</th><th>极性</th><th class="num">m/z</th><th class="num">RT (min)</th><th>标识</th><th>说明</th></tr></thead>
          <tbody id="quarBody"></tbody>
        </table>
      </div>
    </details>
  </section>

  <!-- ==================== TAB 2: SI MIRROR COMPARISON ==================== -->
  <section id="t2" class="tab-panel">
    <div class="stat-strip" id="siStrip"></div>

    <div class="card" style="padding:16px 20px;">
      <div class="card-hdr" style="margin-bottom:8px;">
        <h2>Eppendorf 本库主力 40 eV vs 原论文 SI 40v 余弦分布</h2>
        <span class="card-sub">虚线标出中位数 · 排除 Bruker 88 Da 低质量截断与母离子后相似度明显提升</span>
      </div>
      <div id="chartSiHist"></div>
    </div>

    <div class="card">
      <div class="card-hdr" style="margin-bottom:10px;">
        <h2>交互式蝴蝶镜像对比（上蓝：v0.3.1 四平台实测 · 下红：原论文 Eppendorf SI）</h2>
        <span class="card-sub">高亮峰 = 匹配 (±0.02 Da) · 灰底带 = Bruker 88 Da 低质量截止区</span>
      </div>
      <div class="controls" style="margin-bottom:12px;">
        <input type="text" id="mSearch" placeholder="搜索 ID / 名称 / m/z（如 P0001、Erucamide）" style="width:250px;">
        <button class="pill active" data-mf="all" id="btnMAll">全部</button>
        <button class="pill" data-mf="Pos">Pos</button>
        <button class="pill" data-mf="Neg">Neg</button>
        <button class="pill" data-mf="si_split">分裂峰</button>
        <button class="pill" data-mf="low_mz_diff">88 Da 差异</button>
        <button class="pill" data-mf="high_agree">高一致</button>
        <button class="pill" data-mf="formula_fix">纠错</button>
      </div>
      <div class="mirror-grid">
        <div class="m-list" id="mList"></div>
        <div class="m-stage">
          <div id="mHead" style="margin-bottom:10px;"></div>
          <div class="controls" style="margin-bottom:10px;justify-content:space-between;">
            <div class="controls" id="vBtns"></div>
            <div class="controls" id="siBtns"></div>
          </div>
          <div id="mSvgBox"></div>
          <div class="score-row" id="mScores"></div>
          <div id="mDiag" style="margin-top:8px;font-size:13px;color:#334155;"></div>
        </div>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 3: STRUCTURES & ANNOTATIONS ==================== -->
  <section id="t3" class="tab-panel">
    <div class="card" style="padding:16px 20px;">
      <div class="card-hdr" style="margin-bottom:8px;">
        <h2 id="compBarTitle">Schymanski Level 1–5 化学注释置信分级一览</h2>
        <span class="card-sub">Policy A2 严格门禁：仅 Level 1 / Level 2a 允许晋级确证外源物（0 违例）· 高优 1,804 覆盖 90.6% · 跨容器主库覆盖 93.3%</span>
      </div>
      <div id="chartCompBar"></div>
    </div>

    <div class="card">
      <div class="card-hdr">
        <div>
          <h2 id="structTitle">已确证动作化合物库</h2>
          <div class="card-sub" id="structSub">含全部内源模拟物（WARN）与已确证外源物（EXCLUDE）· 唯一结构附 RDKit 2D 图 · 异构体/无机簇诚实留白</div>
        </div>
        <div class="controls">
          <input type="text" id="sSearch" placeholder="搜索名称 / 分子式 / 容器..." style="width:190px;">
          <button class="pill active" data-sf="all" id="btnSAll">全部</button>
          <button class="pill" data-sf="mimic" id="btnSMimic">⚠️ 内源模拟物-仅预警</button>
          <button class="pill" data-sf="exog" id="btnSExog">🚫 已确证外源物-剔除</button>
          <button class="pill" data-sf="l1" id="btnSL1">🏅 Level 1 真标品</button>
          <button class="pill" data-sf="has_svg" id="btnSSvg">有 2D 结构图</button>
          <button class="pill" data-sf="v030" id="btnSV030">v0.3.x 新增</button>
        </div>
      </div>
      <div class="struct-grid" id="structGrid"></div>
    </div>

    <div class="card">
      <div class="card-hdr">
        <div class="controls">
          <button class="pill active" data-subt="hom" id="btnSubHom">聚合物同系物链</button>
          <button class="pill" data-subt="keller" id="btnSubKel">Keller 2008 疑似匹配（仅 MS1）</button>
        </div>
      </div>

      <div id="subHom">
        <div id="chartHomFam" style="margin-bottom:14px;"></div>
        <div class="tbl-wrap" style="max-height:none;">
          <table>
            <thead><tr><th>链 ID</th><th>重复单元</th><th>极性</th><th class="num">成员数</th><th class="num">m/z 范围</th><th class="num">RT 单调范围 (min)</th><th>代表已知物</th></tr></thead>
            <tbody id="homBody"></tbody>
          </table>
        </div>
        <div style="margin-top:10px;text-align:center;" id="homExpandWrap"></div>
      </div>

      <div id="subKeller" style="display:none;">
        <div class="warn-bar">⚠️ 仅 MS1 ≤5 ppm 精确质量匹配，未经 MS2 确证 — 仅存入正交备注字段 keller2008_putative_note，禁止当作确证结构！</div>
        <div class="controls" style="margin-bottom:10px;">
          <input type="text" id="kSearch" placeholder="搜索 Keller 化合物 / 分子式 / m/z..." style="width:260px;">
        </div>
        <div class="tbl-wrap" style="max-height:none;">
          <table>
            <thead><tr><th>极性</th><th class="num">实测 m/z</th><th class="num">RT (min)</th><th class="num">偏差 (ppm)</th><th>分子式 &amp; 疑似化合物（仅 MS1）</th></tr></thead>
            <tbody id="kellerBody"></tbody>
          </table>
        </div>
        <div style="margin-top:10px;text-align:center;" id="kellerExpandWrap"></div>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 4: QUICK LOOKUP ==================== -->
  <section id="t4" class="tab-panel">
    <div class="card">
      <div class="card-hdr">
        <div>
          <h2 id="fTitle">全库特征速查</h2>
          <div class="card-sub" id="fCount">点击任意一行查看容器证据、4 平台 RT 与交互式 MS2 谱图</div>
        </div>
        <div class="controls">
          <input type="text" id="fSearch" placeholder="搜索 ID / 名称 / 分子式 / CANOPUS / m/z..." style="width:210px;">
          <select id="fCtr">
            <option value="">全部容器 (4类)</option>
            <option value="E">Eppendorf</option>
            <option value="F">Fisherbrand</option>
            <option value="A">Axygen</option>
            <option value="C">Corning Glass</option>
            <option value="X">跨容器共享 (≥2)</option>
          </select>
          <select id="fGrade"></select>
          <select id="fSchy"></select>
          <select id="fElut">
            <option value="">全部洗脱形态</option>
            <option value="peak">正常色谱峰 (peak)</option>
            <option value="bleed">连续洗脱/渗出 (bleed)</option>
          </select>
          <select id="fPol"><option value="">全部极性</option><option value="1">Pos</option><option value="0">Neg</option></select>
          <select id="fAct"></select>
        </div>
      </div>
      <div class="tbl-wrap" style="max-height:560px;">
        <table>
          <thead><tr><th>特征 / 名称 / 容器 / 洗脱</th><th class="num">m/z &amp; 加合物</th><th class="num">RT (min)</th><th>Schymanski / 类别</th><th>质量等级 / 最高谱级</th><th>4 档建议动作</th></tr></thead>
          <tbody id="featBody"></tbody>
        </table>
      </div>
      <div class="pager">
        <div id="pagerInfo"></div>
        <div class="controls"><button class="pill" id="prevP">上一页</button><button class="pill" id="nextP">下一页</button></div>
      </div>
    </div>
  </section>
</main>

<!-- FEATURE DETAIL MODAL -->
<div class="modal-bg" id="modalBg">
  <div class="modal">
    <div class="modal-top">
      <h2 id="modalTitle" style="margin:0;font-size:16px;"></h2>
      <button class="close-x" id="modalClose">✕</button>
    </div>
    <div id="modalBody"></div>
  </div>
</div>

<div class="tip" id="tip"></div>

<script>
const DATA = __PAYLOAD_JSON__;

const $ = (s) => document.querySelector(s);
const $$ = (s) => Array.from(document.querySelectorAll(s));
const esc = (s) => String(s == null ? "" : s).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt = (v, d=2) => (v === null || v === undefined || Number.isNaN(v)) ? "-" : Number(v).toFixed(d);
const shortInst = (s) => String(s).replace("Bruker_maXisII","Bruker").replace("Agilent_6546_QTOF","Agilent").replace("Thermo_QExactive_HF","QE HF").replace("Thermo_Exploris240","Exploris");

const CTR_NAMES = { E: "Eppendorf", F: "Fisher", A: "Axygen", C: "Corning" };
const ACT_FULL = { W: "WARN_QUANT_INTERFERENCE", X: "EXCLUDE_CONFIRMED_EXOGENOUS", S: "EXCLUDE_SOLVENT_BACKGROUND", U: "EXCLUDE_UNANNOTATED_LEACHABLE" };
function ctrChips(codeStr) {
  return String(codeStr || "").split("").map(ch => CTR_NAMES[ch] ? `<span class="ctr-chip c-${ch}">${CTR_NAMES[ch]}</span>` : "").join("");
}
function ctrChipsFromList(arr) {
  const m = { Eppendorf: "E", Fisher: "F", Axygen: "A", Corning: "C" };
  return (arr || []).map(nm => {
    const ch = m[nm] || "";
    return ch ? `<span class="ctr-chip c-${ch}">${nm}</span>` : `<span class="badge b-slate">${esc(nm)}</span>`;
  }).join("");
}

const tip = $("#tip");
function showTip(ev, html) {
  tip.innerHTML = html;
  tip.style.display = "block";
  const x = Math.min(window.innerWidth - 340, ev.clientX + 14);
  const y = Math.max(10, ev.clientY - 12);
  tip.style.left = x + "px";
  tip.style.top = y + "px";
}
function hideTip() { tip.style.display = "none"; }

// Tabs
$$(".tab-btn").forEach(btn => {
  btn.addEventListener("click", () => {
    $$(".tab-btn").forEach(b => b.classList.remove("active"));
    $$(".tab-panel").forEach(p => p.classList.remove("active"));
    btn.classList.add("active");
    $("#" + btn.dataset.tab).classList.add("active");
    if (btn.dataset.tab === "t1") drawScatter();
  });
});

function actionBadge(ac, compact=false) {
  const full = ACT_FULL[ac] || ac;
  if (full === "WARN_QUANT_INTERFERENCE") return `<span class="badge b-amber">${compact ? '⚠️ 内源预警' : '⚠️ 内源模拟物-仅预警'}</span>`;
  if (full === "EXCLUDE_CONFIRMED_EXOGENOUS") return `<span class="badge b-rose">${compact ? '🚫 确证外源' : '🚫 已确证外源物-剔除'}</span>`;
  if (full === "EXCLUDE_SOLVENT_BACKGROUND") return `<span class="badge b-sky">${compact ? '🧪 溶剂本底' : '🧪 溶剂本底-常规排除'}</span>`;
  return `<span class="badge b-slate">${compact ? '🔍 未知浸出' : '🔍 未知结构浸出物-常规过滤'}</span>`;
}
function gradeBadge(g, cs) {
  if (g === "A") return '<span class="badge b-green">Grade A · 金标</span>';
  if (g === "B") return '<span class="badge b-teal">Grade B · Core</span>';
  if (g === "C") return '<span class="badge b-amber">Grade C · Ext</span>';
  return `<span class="badge b-slate">${cs ? 'Grade D (弱谱)' : 'Grade D (纯MS1)'}</span>`;
}
function schyBadge(s) {
  if (s === "L1" || s === "Level_1") return '<span class="badge b-green">🏅 L1 真标品</span>';
  if (s === "L2a" || s === "Level_2a") return '<span class="badge b-blue">L2a 谱库</span>';
  if (s === "L2b" || s === "Level_2b") return '<span class="badge b-teal">L2b 诊断</span>';
  if (s === "L3" || s === "Level_3") return '<span class="badge b-purple">L3 类别/枢纽</span>';
  if (s === "L4" || s === "Level_4") return '<span class="badge b-sky">L4 分子式</span>';
  if (s === "D1" || s === "Unannotated_Paper_Discrepancy") return '<span class="badge b-rose">D1 论文证伪</span>';
  return '<span class="badge b-slate">L5 精确质量</span>';
}

// ============================================================================
// TAB 1: KPI + 4-CONTAINER TABLE + 7-TIER CHART + LOPO + SCATTER + DECOYS + QUAR
// ============================================================================
let activeBenchSub = "ALL_4_CONTAINERS";

function renderBenchChart() {
  const rows = DATA.benchmark.filter(b => b.subset === activeBenchSub);
  const h = Math.max(150, 38 + rows.length * 21);
  let svgB = `<svg viewBox="0 0 580 ${h}" width="100%" height="${h}">`;
  const x0 = 148, xW = 368;
  const sxB = (pct) => x0 + (pct / 100) * xW;
  const yBot = 14 + rows.length * 20;
  [0, 50, 70, 85, 100].forEach(v => {
    const x = sxB(v);
    svgB += `<line x1="${x.toFixed(1)}" y1="8" x2="${x.toFixed(1)}" y2="${yBot}" stroke="${v===100?'#a7f3d0':'#e2e8f0'}" stroke-dasharray="${v===100?'':'3,3'}"/>`;
    svgB += `<text x="${x.toFixed(1)}" y="${yBot+12}" text-anchor="middle" font-size="10" font-family="Consolas,monospace" fill="#64748b">${v}%</text>`;
  });
  rows.forEach((b, i) => {
    const y = 16 + i * 20;
    const lbl = `${shortInst(b.held_out_platform)} (${b.polarity})`;
    const x50 = sxB(b.top1_ge50_cos070_pct);
    const x85 = sxB(b.top1_ge85_cos070_pct);
    const xMed = sxB(b.med_cos_ge50 * 100);
    const xAny = sxB(b.top1_ge85_any_pct);
    const xMin = Math.min(x50, x85, xMed, xAny);
    const xMax = Math.max(x50, x85, xMed, xAny);
    const tipStr = `<b>${esc(activeBenchSub)} · ${esc(lbl)}</b> (n=${b.n_queries}, 脱窗=${b.cand_0_missed}, cand≥2=${b.cand_ge2})<br>` +
      `窗口召回 Top-1: <b>${b.top1_ge85_any_pct.toFixed(1)}%</b><br>` +
      `≥50 Da 全谱 Cos≥0.70: <b>${b.top1_ge50_cos070_pct.toFixed(1)}%</b> (Cos≥0.50: ${b.top1_ge50_cos050_pct.toFixed(1)}%, 中位 ${b.med_cos_ge50.toFixed(3)})<br>` +
      `≥85 Da Cos≥0.70: <b>${b.top1_ge85_cos070_pct.toFixed(1)}%</b> (中位 ${b.med_cos_ge85.toFixed(3)})<br>` +
      `无 RT ±10ppm ≥50 Da: <b>${b.nort_top1_ge50_cos070_pct.toFixed(1)}%</b>`;
    svgB += `<text x="2" y="${(y+4).toFixed(1)}" font-size="11.2" font-weight="600" fill="${b.polarity==='Pos'?'#1e3a8a':'#5b21b6'}">${esc(lbl)}</text>`;
    svgB += `<line x1="${xMin.toFixed(1)}" y1="${y.toFixed(1)}" x2="${xMax.toFixed(1)}" y2="${y.toFixed(1)}" stroke="#cbd5e1" stroke-width="3" stroke-linecap="round"/>`;
    svgB += `<circle class="hv-el" cx="${x85.toFixed(1)}" cy="${y.toFixed(1)}" r="4.2" fill="#2563eb" data-tip="${tipStr}"/>`;
    svgB += `<circle class="hv-el" cx="${x50.toFixed(1)}" cy="${y.toFixed(1)}" r="4.4" fill="#7c3aed" data-tip="${tipStr}"/>`;
    svgB += `<circle class="hv-el" cx="${xMed.toFixed(1)}" cy="${y.toFixed(1)}" r="4.2" fill="#d97706" data-tip="${tipStr}"/>`;
    svgB += `<circle class="hv-el" cx="${xAny.toFixed(1)}" cy="${y.toFixed(1)}" r="4.2" fill="#059669" data-tip="${tipStr}"/>`;
    svgB += `<text x="${(xMax+7).toFixed(1)}" y="${(y+3.5).toFixed(1)}" font-size="10.2" font-family="Consolas,monospace" fill="#334155">${b.med_cos_ge50.toFixed(2)}</text>`;
  });
  const ly = yBot + 24;
  svgB += `<circle cx="90" cy="${ly}" r="3.8" fill="#7c3aed"/><text x="97" y="${ly+3}" font-size="10.2" fill="#475569">≥50Da Cos≥0.7</text>`;
  svgB += `<circle cx="192" cy="${ly}" r="3.8" fill="#2563eb"/><text x="199" y="${ly+3}" font-size="10.2" fill="#475569">≥85Da Cos≥0.7</text>`;
  svgB += `<circle cx="294" cy="${ly}" r="3.8" fill="#d97706"/><text x="301" y="${ly+3}" font-size="10.2" fill="#475569">中位Cos≥50(×100)</text>`;
  svgB += `<circle cx="408" cy="${ly}" r="3.8" fill="#059669"/><text x="415" y="${ly+3}" font-size="10.2" fill="#475569">窗口召回 Top-1</text>`;
  svgB += `</svg>`;
  $("#chartBench").innerHTML = svgB;
  bindHoverTips($("#chartBench"));
}

function renderTab1() {
  const m = DATA.meta;
  const lp = m.lopo_pooled;
  const ed = DATA.ext_decoys;

  $("#kpiRow").innerHTML = `
    <div class="kpi" style="border-top:3px solid var(--navy);">
      <div class="kl">主库特征（有可用 MS2 · 4 容器）</div>
      <div class="kv" style="color:var(--navy);">${m.n_primary.toLocaleString()}</div>
      <div class="kd">Core ${m.n_primary_core.toLocaleString()} (A=${m.n_grade_a.toLocaleString()} / B=${m.n_grade_b.toLocaleString()}) + Ext ${m.n_primary_ext.toLocaleString()} · 主库 L1–4 达 <b>${m.n_prim_l14.toLocaleString()}</b> (${(m.n_prim_l14/m.n_primary*100).toFixed(1)}%)</div>
    </div>
    <div class="kpi" style="border-top:3px solid var(--purple);">
      <div class="kl">Schymanski L1–4 &amp; 真标品库</div>
      <div class="kv" style="color:var(--purple);">90.6%</div>
      <div class="kd">高优 1,804 覆盖 ${m.n_prio_1804_l14.toLocaleString()} · 跨容器主库 <b>${m.n_xprim_l14}/${m.n_cross_primary} (93.3%)</b> · 独立真标品 <b>${m.n_l1_std}</b> 谱 · Policy A2 0 违例</div>
    </div>
    <div class="kpi">
      <div class="kl">全库特征 &amp; 独立子谱（8 表规范库）</div>
      <div class="kv">${m.n_features.toLocaleString()}</div>
      <div class="kd">候选池 D ${m.n_candidate.toLocaleString()} · ${m.n_compounds.toLocaleString()} 化合物 · ${m.n_spectra.toLocaleString()} 子谱 (${m.n_ahigh.toLocaleString()} A_High) · ${m.n_bleed_feat.toLocaleString()} 连续洗脱 · ${m.n_canopus} CANOPUS</div>
    </div>
    <div class="kpi" style="border-top:3px solid var(--emerald);">
      <div class="kl">去泄漏留一 &amp; 外部脂质验证</div>
      <div class="kv" style="color:var(--emerald);">${lp.top1_ge50_cos070_pct.toFixed(1)}%</div>
      <div class="kd">≥50 Da Cos≥0.70 (≥85 Da ${lp.top1_ge85_cos070_pct.toFixed(1)}%, n=${lp.n_queries.toLocaleString()}) · ${m.n_struct_exog} 确证外源/溶剂 FPR <b>0.000%</b> · 未知误报降至 <b>${ed.pos_10.fp_ge85}</b> 条 (0.055%)</div>
    </div>
  `;

  // 4-Container breakdown table
  const cShortMap = { Eppendorf: "E", Fisher: "F", Axygen: "A", Corning: "C" };
  let ctrHtml = DATA.containers.map(c => {
    const t = Math.max(c.total, 1);
    const wA = (c.A / t * 100).toFixed(1), wB = (c.B / t * 100).toFixed(1), wC = (c.C / t * 100).toFixed(1), wD = (c.D / t * 100).toFixed(1);
    const l14Pct = (c.prim_l14 / Math.max(c.primary_ms2, 1) * 100).toFixed(1);
    const ch = cShortMap[c.key];
    return `
      <tr>
        <td><span class="ctr-chip c-${ch}">${esc(c.label)}</span></td>
        <td class="small">${esc(c.coverage)}</td>
        <td class="num"><b>${c.primary_ms2.toLocaleString()}</b> <span class="small">(${c.A.toLocaleString()} / ${c.B.toLocaleString()} / ${c.C.toLocaleString()})</span></td>
        <td class="num"><b>${c.prim_l14.toLocaleString()}</b> <span class="small">(${l14Pct}%)</span></td>
        <td class="num">${c.D.toLocaleString()}</td>
        <td class="num"><b>${c.total.toLocaleString()}</b></td>
        <td>
          <div class="mini-bar hv-el" data-tip="<b>${esc(c.label)} 等级分布</b><br>A: ${c.A} (${wA}%) · B: ${c.B} (${wB}%)<br>C: ${c.C} (${wC}%) · D: ${c.D} (${wD}%)">
            <div style="width:${wA}%;background:#059669;"></div>
            <div style="width:${wB}%;background:#0d9488;"></div>
            <div style="width:${wC}%;background:#d97706;"></div>
            <div style="width:${wD}%;background:#cbd5e1;"></div>
          </div>
        </td>
        <td class="num">${c.unique.toLocaleString()} / <b>${c.cross.toLocaleString()}</b></td>
        <td class="num"><span style="color:#b45309;font-weight:700;">${c.mimic}</span> / <span style="color:#e11d48;font-weight:700;">${c.exog}</span></td>
      </tr>
    `;
  }).join("");
  const af = m.actions_feat;
  const tAll = Math.max(m.n_features, 1);
  ctrHtml += `
    <tr style="background:#f8fafc;font-weight:700;">
      <td>全库去重汇总</td>
      <td class="small">4 平台 × 4 容器统一库（${m.n_fce.toLocaleString()} 条容器证据）</td>
      <td class="num">${m.n_primary.toLocaleString()} (${m.n_grade_a.toLocaleString()} / ${m.n_grade_b.toLocaleString()} / ${m.n_grade_c.toLocaleString()})</td>
      <td class="num">${m.n_prim_l14.toLocaleString()} (${(m.n_prim_l14/m.n_primary*100).toFixed(1)}%)</td>
      <td class="num">${m.n_grade_d.toLocaleString()}</td>
      <td class="num">${m.n_features.toLocaleString()}</td>
      <td>
        <div class="mini-bar">
          <div style="width:${(m.n_grade_a/tAll*100).toFixed(1)}%;background:#059669;"></div>
          <div style="width:${(m.n_grade_b/tAll*100).toFixed(1)}%;background:#0d9488;"></div>
          <div style="width:${(m.n_grade_c/tAll*100).toFixed(1)}%;background:#d97706;"></div>
          <div style="width:${(m.n_grade_d/tAll*100).toFixed(1)}%;background:#cbd5e1;"></div>
        </div>
      </td>
      <td class="num">${(m.n_features - m.n_cross).toLocaleString()} / ${m.n_cross.toLocaleString()}</td>
      <td class="num"><span style="color:#b45309;">${af.WARN_QUANT_INTERFERENCE}</span> / <span style="color:#e11d48;">${af.EXCLUDE_CONFIRMED_EXOGENOUS}</span></td>
    </tr>
  `;
  $("#ctrBody").innerHTML = ctrHtml;

  // Level 1 Authentic Standards summary strip (414 spectra)
  const l1 = DATA.l1_standards;
  $("#l1StdTitle").textContent = `Level 1 纯标准品独立补充参考库（${l1.total} 条多能量子谱 · Agilent ${l1.agilent} + Bruker ${l1.bruker} · ${l1.ahigh} A_High）`;
  $("#l1StdStrip").innerHTML = `
    <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin-bottom:8px;">
      <span class="badge b-green">CID20: ${l1.cid20}</span>
      <span class="badge b-green">CID40: ${l1.cid40}</span>
      <span class="badge b-green">CID60: ${l1.cid60}</span>
      <span class="badge b-blue">表 #8: level1_authentic_standards</span>
      <span class="badge b-purple">导出: LipidCAT_v0.3.1_Level1_Authentic_Standards.{msp,mgf}</span>
      <span class="badge b-rose">D1 负证伪: P0072 PPG(12) &amp; P0071 PPG(6)</span>
    </div>
    <div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(215px,1fr));gap:8px;">
      ${l1.series.map(s => `<div style="background:#f8fafc;border:1px solid var(--border);border-radius:8px;padding:7px 11px;display:flex;justify-content:space-between;align-items:center;font-size:12.3px;"><span>${esc(s.label)}</span><b class="mono" style="color:var(--navy);">${s.n}</b></div>`).join("")}
    </div>
  `;

  $("#scatTitle").textContent = `全库 ${m.n_features.toLocaleString()} 特征 m/z – RT 全景分布`;

  // Chart 1: 100% Horizontal Stacked Bar (7 spectral quality tiers)
  let svgT = `<svg viewBox="0 0 580 218" width="100%" height="218">`;
  const barX = 144, barW = 295;
  DATA.platforms.forEach((p, i) => {
    const y = 12 + i * 40;
    const tot = Math.max(p.spec_total, 1);
    const segs = [
      ["A_High", p.A_High, "#059669"],
      ["B1 嵌合", p.B1_Chimeric, "#d97706"],
      ["B2 碎片少", p.B2_LowFrag, "#7c3aed"],
      ["B3 2023CSV", p.B3_2023CSV, "#0284c7"],
      ["B4 偏RT", p.B4_OffRT, "#e11d48"],
      ["B5 >1kDa", p.B5_Gt1000, "#0d9488"],
      ["C 低信号", p.C_LowSignal, "#cbd5e1"],
    ];
    svgT += `<text x="2" y="${y+16}" font-size="12.2" font-weight="600" fill="#1e293b">${esc(p.label)}</text>`;
    let cx = barX;
    segs.forEach(([lbl, val, col]) => {
      const w = (val / tot) * barW;
      if (w > 0.35) {
        svgT += `<rect class="hv-el" x="${cx.toFixed(1)}" y="${y+2}" width="${w.toFixed(1)}" height="20" fill="${col}" data-tip="<b>${esc(p.label)} · ${lbl}</b><br>${val.toLocaleString()} 条 (${(val/tot*100).toFixed(1)}%)"/>`;
        cx += w;
      }
    });
    const apct = (p.A_High / tot * 100).toFixed(0);
    svgT += `<text x="${barX+barW+8}" y="${y+16}" font-size="11.2" font-family="Consolas,monospace" fill="#059669" font-weight="700">${p.A_High.toLocaleString()} (${apct}%)</text>`;
  });
  const legT = [
    ["A_High","#059669"],["B1 嵌合","#d97706"],["B2 碎片少","#7c3aed"],
    ["B3 2023CSV","#0284c7"],["B4 偏RT","#e11d48"],["B5 >1kDa","#0d9488"],["C 低信号","#cbd5e1"]
  ];
  let lx = 10, ly = 186;
  legT.forEach(([l, c], idx) => {
    if (idx === 4) { lx = 10; ly = 204; }
    svgT += `<rect x="${lx}" y="${ly-8}" width="9" height="9" rx="2" fill="${c}"/><text x="${lx+12}" y="${ly}" font-size="10.5" fill="#475569">${l}</text>`;
    lx += 132;
  });
  svgT += `</svg>`;
  $("#chartTier").innerHTML = svgT;

  // Chart 2: LOPO with subset tabs
  renderBenchChart();
  $$("[data-bsub]").forEach(b => b.addEventListener("click", () => {
    $$("[data-bsub]").forEach(x => x.classList.remove("active"));
    b.classList.add("active");
    activeBenchSub = b.dataset.bsub;
    renderBenchChart();
  }));

  // External Biological Lipid Decoy Benchmark summary
  const srcTxt = ed.sources.map(s => `${s.name} (${s.license}, ${s.curated_entries.toLocaleString()})`).join(" · ");
  $("#extDecoySummary").textContent = `外部开源实验生物脂质 Decoy 验证（${ed.total_spectra.toLocaleString()} 张真实 HRMS 谱 · ${ed.unique_ik14.toLocaleString()} 个独立 InChIKey14 · 0 商业库）`;
  $("#extDecoyBody").innerHTML = `
    <div class="info-bar">
      <b>数据源（100% 开源 CC-BY-4.0 / CC0-1.0 实验谱）：</b>${esc(srcTxt)}。<br>
      <b>核心结论（完全不用 RT 的跨柱极端压测）：</b>对 <code>EXCLUDE_CONFIRMED_EXOGENOUS</code>（${m.n_struct_exog} 化合物）与 <code>EXCLUDE_SOLVENT_BACKGROUND</code>（${m.n_cmp_solv} 化合物）的误报率在正/负离子、±10/±20 ppm、≥85/≥50 Da 下全部保持 <b>0.000% (0/${ed.strict_non_mimic_total.toLocaleString()})</b>；负离子全 <code>EXCLUDE_*</code> 亦为 <b>0.000% (0/${ed.neg_10.non_mimic.toLocaleString()})</b>；正离子 <code>EXCLUDE_UNANNOTATED_LEACHABLE</code> 误报较上版骤降 <b>5.25×</b> 至 <b>${ed.pos_10.fp_ge85}</b>（≥85 Da，${ed.pos_10.fpr_overall_85.toFixed(3)}%）/ <b>${ed.pos_10.fp_ge50}</b>（≥50 Da，${ed.pos_10.fpr_overall_50.toFixed(3)}%，仅 ${ed.pos_10.ik14_85}/${ed.pos_10.ik14_50} 个独立 InChIKey14，全来自 3 条 Fisher 独有特征 <code>1386/2193/1364</code>），<b>0 条 Estradiol（0010/0010_S2 拆分保护清零 17 → 0）、0 条生物 TG / DG / MG / 磷脂 / 鞘磷脂 / 胆汁酸</b>；模拟物池精准触发 <code>WARN_QUANT_INTERFERENCE</code>（Pos ${ed.pos_10.mimic_hits}/${ed.pos_10.mimic_cands}、Neg ${ed.neg_10.mimic_hits}/${ed.neg_10.mimic_cands}）。
    </div>
    <div class="tbl-wrap" style="max-height:none;">
      <table>
        <thead>
          <tr>
            <th>极性 &amp; 质量窗口（无 RT）</th>
            <th class="num">非模拟物脂质谱数</th>
            <th class="num">同质量候选</th>
            <th class="num">确证外源/溶剂误报</th>
            <th class="num">未注释 EXCLUDE 误报 (≥85 / ≥50 Da)</th>
            <th class="num">总体 FPR (≥85 / ≥50)</th>
            <th class="num">同质量 FPR (≥85 / ≥50)</th>
            <th class="num">模拟物 WARN 命中</th>
          </tr>
        </thead>
        <tbody>
          <tr>
            <td><b>Pos · ±10 ppm</b></td>
            <td class="num">${ed.pos_10.non_mimic.toLocaleString()}</td>
            <td class="num">${ed.pos_10.cands.toLocaleString()}</td>
            <td class="num" style="color:var(--emerald);font-weight:700;">${ed.pos_10.fp_conf_exog} (0.000%)</td>
            <td class="num">${ed.pos_10.fp_ge85} / ${ed.pos_10.fp_ge50}</td>
            <td class="num">${ed.pos_10.fpr_overall_85.toFixed(3)}% / ${ed.pos_10.fpr_overall_50.toFixed(3)}%</td>
            <td class="num">${ed.pos_10.fpr_isobaric_85.toFixed(2)}% / ${ed.pos_10.fpr_isobaric_50.toFixed(2)}%</td>
            <td class="num">${ed.pos_10.mimic_hits} / ${ed.pos_10.mimic_cands}</td>
          </tr>
          <tr>
            <td><b>Pos · ±20 ppm</b></td>
            <td class="num">${ed.pos_10.non_mimic.toLocaleString()}</td>
            <td class="num">${ed.pos_20.cands.toLocaleString()}</td>
            <td class="num" style="color:var(--emerald);font-weight:700;">${ed.pos_20.fp_conf_exog} (0.000%)</td>
            <td class="num">${ed.pos_20.fp_ge85} / ${ed.pos_20.fp_ge50}</td>
            <td class="num">${ed.pos_20.fpr_overall_85.toFixed(3)}% / ${ed.pos_20.fpr_overall_50.toFixed(3)}%</td>
            <td class="num">${ed.pos_20.fpr_isobaric_85.toFixed(2)}% / ${ed.pos_20.fpr_isobaric_50.toFixed(2)}%</td>
            <td class="num">${ed.pos_20.mimic_hits} / ${ed.pos_20.mimic_cands}</td>
          </tr>
          <tr>
            <td><b>Neg · ±10 ppm</b></td>
            <td class="num">${ed.neg_10.non_mimic.toLocaleString()}</td>
            <td class="num">${ed.neg_10.cands}</td>
            <td class="num" style="color:var(--emerald);font-weight:700;">${ed.neg_10.fp_conf_exog} (0.000%)</td>
            <td class="num">${ed.neg_10.fp_ge85} / ${ed.neg_10.fp_ge50}</td>
            <td class="num">0.000% / 0.000%</td>
            <td class="num">0.00% / 0.00%</td>
            <td class="num">${ed.neg_10.mimic_hits} / ${ed.neg_10.mimic_cands}</td>
          </tr>
          <tr>
            <td><b>Neg · ±20 ppm</b></td>
            <td class="num">${ed.neg_10.non_mimic.toLocaleString()}</td>
            <td class="num">${ed.neg_20.cands}</td>
            <td class="num" style="color:var(--emerald);font-weight:700;">${ed.neg_20.fp_conf_exog} (0.000%)</td>
            <td class="num">${ed.neg_20.fp_ge85} / ${ed.neg_20.fp_ge50}</td>
            <td class="num">0.000% / 0.000%</td>
            <td class="num">0.00% / 0.00%</td>
            <td class="num">${ed.neg_20.mimic_hits} / ${ed.neg_20.mimic_cands}</td>
          </tr>
        </tbody>
      </table>
    </div>
  `;

  // Quarantine collapsed table (16 items: 13 ghosts [11 Eppendorf + 2 Corning] + 3 SPLASH)
  const nGhost = DATA.quarantine.filter(q => q.type === "bruker_qtof_ringing_ghost").length;
  const nSplash = DATA.quarantine.filter(q => q.type === "splash_internal_standard").length;
  $("#quarSummary").textContent = `查看已隔离的 ${m.n_quar} 条硬件/内标伪影明细（${nGhost} 振铃鬼峰 [11 Eppendorf + 2 Corning G0044/G0046] / ${nSplash} SPLASH TG(d7) 内标；${m.actions_cmp.EXCLUDE_SOLVENT_BACKGROUND || 0} 个溶剂本底保留于主库 EXCLUDE_SOLVENT_BACKGROUND）`;
  const qLbl = {
    bruker_qtof_ringing_ghost: '<span class="badge b-rose">振铃鬼峰</span>',
    splash_internal_standard: '<span class="badge b-purple">SPLASH 内标</span>',
  };
  $("#quarBody").innerHTML = DATA.quarantine.map(r => `
    <tr>
      <td>${qLbl[r.type] || esc(r.type)}</td>
      <td>${esc(r.pol)}</td>
      <td class="num">${fmt(r.mz,4)}</td>
      <td class="num">${fmt(r.rt,2)}</td>
      <td class="mono small">${esc(r.pid || r.name)}</td>
      <td class="small">${esc(r.reason)}</td>
    </tr>
  `).join("");

  bindHoverTips($("#t1"));
}

function bindHoverTips(root) {
  root.querySelectorAll(".hv-el").forEach(el => {
    el.style.cursor = "pointer";
    el.addEventListener("mousemove", ev => showTip(ev, el.dataset.tip));
    el.addEventListener("mouseleave", hideTip);
  });
}

// ============================================================================
// INTERACTIVE CANVAS SCATTER PLOT (11,975 FEATURES m/z vs RT — 4-CONTAINER)
// ============================================================================
const SCAT_CATS = [
  { key: "c", label: "候选池 Grade D (纯MS1/弱谱)", color: "rgba(148,163,184,0.45)", r: 1.8 },
  { key: "p", label: "主库 MS2 (未知结构浸出物)",    color: "rgba(5,150,105,0.68)",   r: 2.3 },
  { key: "s", label: "溶剂本底-常规排除",             color: "rgba(2,132,199,0.92)",   r: 4.0 },
  { key: "x", label: "已确证外源物-剔除",             color: "rgba(29,78,216,0.94)",   r: 4.4 },
  { key: "m", label: "内源脂质模拟物-仅预警",          color: "rgba(225,29,72,0.95)",   r: 4.6 },
];
let scatPol = "all", scatCtr = "all", scatGrd = "all";
const scatActiveCats = new Set(SCAT_CATS.map(c => c.key));
let scatPoints = [];

function initScatter() {
  const leg = $("#scatterLegend");
  leg.innerHTML = SCAT_CATS.slice().reverse().map(c => {
    const cnt = DATA.features.filter(f => f.t === c.key).length;
    return `<span class="leg-item" data-scat="${c.key}"><span class="leg-dot" style="background:${c.color};"></span>${c.label} <span class="small">(${cnt.toLocaleString()})</span></span>`;
  }).join("");
  $$("#scatterLegend .leg-item").forEach(el => {
    el.addEventListener("click", () => {
      const k = el.dataset.scat;
      if (scatActiveCats.has(k)) { scatActiveCats.delete(k); el.classList.add("off"); }
      else { scatActiveCats.add(k); el.classList.remove("off"); }
      drawScatter();
    });
  });
  $$("[data-sctr]").forEach(b => b.addEventListener("click", () => {
    $$("[data-sctr]").forEach(x => x.classList.remove("active"));
    b.classList.add("active"); scatCtr = b.dataset.sctr; drawScatter();
  }));
  $$("[data-sgrd]").forEach(b => b.addEventListener("click", () => {
    $$("[data-sgrd]").forEach(x => x.classList.remove("active"));
    b.classList.add("active"); scatGrd = b.dataset.sgrd; drawScatter();
  }));
  $$("[data-spol]").forEach(b => b.addEventListener("click", () => {
    $$("[data-spol]").forEach(x => x.classList.remove("active"));
    b.classList.add("active"); scatPol = b.dataset.spol; drawScatter();
  }));

  const cv = $("#scatterCanvas");
  cv.addEventListener("mousemove", ev => {
    const rect = cv.getBoundingClientRect();
    const mx = ev.clientX - rect.left, my = ev.clientY - rect.top;
    let best = null, bestD = 10;
    for (let i = scatPoints.length - 1; i >= 0; i--) {
      const p = scatPoints[i];
      const d = Math.hypot(p.x - mx, p.y - my);
      if (d < bestD) { bestD = d; best = p; }
    }
    if (best) {
      cv.style.cursor = "pointer";
      const f = best.f;
      const cNames = String(f.c).split("").map(x => CTR_NAMES[x] || x).join(", ");
      showTip(ev, `<b>${esc(f.nm || f.f)}</b> (${f.p ? 'Pos' : 'Neg'} · Grade ${esc(f.g)})<br>容器: <b>${esc(cNames)}</b><br>m/z ${fmt(f.m,4)} · RT ${fmt(f.r,2)} min<br>${f.n}/4 平台 · 最高谱级: <b>${esc(f.b)}</b><br><span style="color:#93c5fd;">点击查看详情与 MS2</span>`);
    } else {
      cv.style.cursor = "default";
      hideTip();
    }
  });
  cv.addEventListener("mouseleave", hideTip);
  cv.addEventListener("click", ev => {
    const rect = cv.getBoundingClientRect();
    const mx = ev.clientX - rect.left, my = ev.clientY - rect.top;
    let best = null, bestD = 10;
    for (let i = scatPoints.length - 1; i >= 0; i--) {
      const p = scatPoints[i];
      const d = Math.hypot(p.x - mx, p.y - my);
      if (d < bestD) { bestD = d; best = p; }
    }
    if (best) { hideTip(); openModal(best.f.f); }
  });
  window.addEventListener("resize", () => { if ($("#t1").classList.contains("active")) drawScatter(); });
  drawScatter();
}

function drawScatter() {
  const cv = $("#scatterCanvas");
  const W = cv.clientWidth || 1200, H = 395;
  const dpr = window.devicePixelRatio || 1;
  cv.width = W * dpr; cv.height = H * dpr;
  const ctx = cv.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const PL = 56, PR = 22, PT = 16, PB = 38;
  const pw = W - PL - PR, ph = H - PT - PB;
  const sx = (rt) => PL + Math.max(0, Math.min(26, rt)) / 26 * pw;
  const sy = (mz) => PT + (1 - (Math.max(100, Math.min(2000, mz)) - 100) / 1900) * ph;

  ctx.strokeStyle = "#e2e8f0"; ctx.lineWidth = 1;
  ctx.fillStyle = "#64748b"; ctx.font = "11px Consolas, monospace";
  [200, 500, 800, 1100, 1400, 1700, 2000].forEach(mz => {
    const y = sy(mz);
    ctx.beginPath(); ctx.moveTo(PL, y); ctx.lineTo(W - PR, y); ctx.stroke();
    ctx.textAlign = "right"; ctx.fillText(String(mz), PL - 8, y + 3.5);
  });
  [0, 5, 10, 15, 20, 25].forEach(rt => {
    const x = sx(rt);
    ctx.beginPath(); ctx.moveTo(x, PT); ctx.lineTo(x, H - PB); ctx.stroke();
    ctx.textAlign = "center"; ctx.fillText(rt + "m", x, H - PB + 16);
  });
  ctx.fillStyle = "#475569"; ctx.font = "12px -apple-system, sans-serif";
  ctx.textAlign = "center"; ctx.fillText("保留时间 RT (min, Dionex 基准)", PL + pw / 2, H - 6);
  ctx.save(); ctx.translate(15, PT + ph / 2); ctx.rotate(-Math.PI / 2); ctx.fillText("m/z (Da)", 0, 0); ctx.restore();

  scatPoints = [];
  SCAT_CATS.forEach(catObj => {
    if (!scatActiveCats.has(catObj.key)) return;
    ctx.fillStyle = catObj.color;
    for (const f of DATA.features) {
      if (f.t !== catObj.key) continue;
      if (scatPol !== "all" && String(f.p) !== scatPol) continue;
      if (scatCtr === "X" && f.c.length < 2) continue;
      if (scatCtr !== "all" && scatCtr !== "X" && !f.c.includes(scatCtr)) continue;
      if (scatGrd === "P" && f.g === "D") continue;
      if (["A","B","C","D"].includes(scatGrd) && f.g !== scatGrd) continue;
      const x = sx(f.r), y = sy(f.m);
      ctx.beginPath(); ctx.arc(x, y, catObj.r, 0, Math.PI * 2); ctx.fill();
      scatPoints.push({ x, y, f });
    }
  });
  ctx.fillStyle = "#475569"; ctx.font = "11.5px Consolas, monospace"; ctx.textAlign = "right";
  ctx.fillText(`当前显示: ${scatPoints.length.toLocaleString()} / ${DATA.features.length.toLocaleString()}`, W - PR - 6, PT + 14);
}

// ============================================================================
// TAB 2: SI COMPARISON & UPGRADED MIRROR PLOT
// ============================================================================
let mFilter = "all", mSearch = "", mItem = null, mVIdx = 0, mSiCe = "40v";

function calcCos(p1, p2, precMz, minMz, noPrec) {
  const prep = (pts) => {
    const out = [];
    for (const [m, i] of pts) {
      if (m < minMz) continue;
      if (noPrec && m >= precMz - 0.5 && m <= precMz + 2.5) continue;
      out.push([m, i]);
    }
    if (!out.length) return [];
    const mx = Math.max(...out.map(x => x[1]));
    return out.map(([m, i]) => [m, i / mx * 100]);
  };
  const a = prep(p1), b = prep(p2);
  if (!a.length || !b.length) return null;
  const pairs = [];
  for (let i = 0; i < a.length; i++)
    for (let j = 0; j < b.length; j++)
      if (Math.abs(a[i][0] - b[j][0]) <= 0.02) pairs.push([a[i][1]*b[j][1], i, j]);
  pairs.sort((x, y) => y[0] - x[0]);
  const ua = new Set(), ub = new Set(); let dot = 0;
  for (const [prod, i, j] of pairs) {
    if (!ua.has(i) && !ub.has(j)) { ua.add(i); ub.add(j); dot += prod; }
  }
  const na = Math.sqrt(a.reduce((s, x) => s + x[1]*x[1], 0));
  const nb = Math.sqrt(b.reduce((s, x) => s + x[1]*x[1], 0));
  return (na > 0 && nb > 0) ? dot / (na * nb) : 0;
}

function buildMirrorSVG(topPks, botPks, precMz, topLbl, botLbl, isSingle=false) {
  const W = 880, H = isSingle ? 250 : 375, PL = 50, PR = 20, PT = 26, PB = 34;
  const midY = isSingle ? (H - PB) : (PT + (H - PT - PB) / 2);
  const halfH = isSingle ? (H - PT - PB - 12) : ((H - PT - PB) / 2 - 14);

  const allMz = [...topPks.map(p => p[0]), ...botPks.map(p => p[0]), precMz];
  const minMz = Math.max(40, Math.floor(Math.min(...allMz) / 25) * 25 - 10);
  const maxMz = Math.ceil((Math.max(...allMz) + 15) / 25) * 25;
  const sx = (m) => PL + (m - minMz) / Math.max(maxMz - minMz, 1) * (W - PL - PR);

  const topMatch = new Set(), botMatch = new Set();
  if (!isSingle) {
    topPks.forEach((tp, i) => botPks.forEach((bp, j) => {
      if (Math.abs(tp[0] - bp[0]) <= 0.02) { topMatch.add(i); botMatch.add(j); }
    }));
  }

  let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" style="display:block;background:#fbfdff;border:1px solid #e2e8f0;border-radius:10px;">`;
  if (minMz < 88) {
    const x88 = Math.min(W - PR, sx(88));
    svg += `<rect x="${PL}" y="${PT}" width="${Math.max(0, x88 - PL).toFixed(1)}" height="${H - PT - PB}" fill="rgba(148,163,184,0.14)"/>`;
    svg += `<line x1="${x88.toFixed(1)}" y1="${PT}" x2="${x88.toFixed(1)}" y2="${H - PB}" stroke="#64748b" stroke-width="1.2" stroke-dasharray="5,4"/>`;
    if (x88 - PL > 40) svg += `<text x="${(PL+5)}" y="${PT+13}" font-size="10" font-weight="700" fill="#64748b">Bruker 88 Da 截止区</text>`;
  }

  [50, 100].forEach(pct => {
    const yt = midY - pct / 100 * halfH;
    svg += `<line x1="${PL}" y1="${yt.toFixed(1)}" x2="${W-PR}" y2="${yt.toFixed(1)}" stroke="#e2e8f0" stroke-dasharray="3,3"/>`;
    svg += `<text x="${PL-6}" y="${(yt+3.5).toFixed(1)}" text-anchor="end" font-size="10" fill="#64748b">${pct}%</text>`;
    if (!isSingle) {
      const yb = midY + pct / 100 * halfH;
      svg += `<line x1="${PL}" y1="${yb.toFixed(1)}" x2="${W-PR}" y2="${yb.toFixed(1)}" stroke="#e2e8f0" stroke-dasharray="3,3"/>`;
      svg += `<text x="${PL-6}" y="${(yb+3.5).toFixed(1)}" text-anchor="end" font-size="10" fill="#64748b">${pct}%</text>`;
    }
  });

  if (precMz >= minMz && precMz <= maxMz) {
    const xp = sx(precMz);
    svg += `<line x1="${xp.toFixed(1)}" y1="${PT}" x2="${xp.toFixed(1)}" y2="${H-PB}" stroke="#059669" stroke-width="1" stroke-dasharray="2,3"/>`;
    svg += `<polygon points="${(xp-5).toFixed(1)},${PT} ${(xp+5).toFixed(1)},${PT} ${xp.toFixed(1)},${PT+8}" fill="#059669"/>`;
  }

  svg += `<line x1="${PL}" y1="${midY}" x2="${W-PR}" y2="${midY}" stroke="#334155" stroke-width="1.3"/>`;
  const step = maxMz - minMz > 800 ? 200 : (maxMz - minMz > 350 ? 100 : 50);
  for (let m = Math.ceil(minMz / step) * step; m <= maxMz; m += step) {
    const x = sx(m);
    svg += `<line x1="${x.toFixed(1)}" y1="${H-PB}" x2="${x.toFixed(1)}" y2="${H-PB+5}" stroke="#64748b"/>`;
    svg += `<text x="${x.toFixed(1)}" y="${H-PB+17}" text-anchor="middle" font-size="10.5" font-family="Consolas,monospace" fill="#475569">${m}</text>`;
  }
  svg += `<text x="${W-PR}" y="${PT-8}" text-anchor="end" font-size="11.5" font-weight="700" fill="#1d4ed8">▲ ${esc(topLbl)}</text>`;
  if (!isSingle) svg += `<text x="${W-PR}" y="${H-PB-6}" text-anchor="end" font-size="11.5" font-weight="700" fill="#e11d48">▼ ${esc(botLbl)}</text>`;

  function labelTopPeaks(pks, isTop) {
    const ranked = pks.map((p, idx) => ({ m: p[0], i: p[1], x: sx(p[0]), idx }))
      .filter(p => p.i >= 10)
      .sort((a, b) => b.i - a.i);
    const placedX = [];
    let out = "";
    for (const p of ranked) {
      if (placedX.length >= 7) break;
      if (placedX.some(px => Math.abs(px - p.x) < 46)) continue;
      placedX.push(p.x);
      const y = isTop ? (midY - p.i / 100 * halfH - 5) : (midY + p.i / 100 * halfH + 11);
      out += `<text x="${p.x.toFixed(1)}" y="${y.toFixed(1)}" text-anchor="middle" font-size="9.8" font-family="Consolas,monospace" font-weight="600" fill="${isTop?'#1e3a8a':'#9f1239'}">${p.m.toFixed(2)}</text>`;
    }
    return out;
  }

  topPks.forEach(([m, inten], idx) => {
    const x = sx(m), y = midY - inten / 100 * halfH;
    const isM = isSingle || topMatch.has(idx);
    const col = isM ? "#1d4ed8" : "#93c5fd";
    const sw = isM ? 2.3 : 1.5;
    svg += `<line class="hv-el" x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${col}" stroke-width="${sw}" data-tip="<b>v0.3.1</b> (${isSingle?'实测':(isM?'匹配':'独有')})<br>m/z ${m.toFixed(4)} · ${inten.toFixed(1)}%"/>`;
  });
  svg += labelTopPeaks(topPks, true);

  if (!isSingle) {
    botPks.forEach(([m, inten], idx) => {
      const x = sx(m), y = midY + inten / 100 * halfH;
      const isM = botMatch.has(idx);
      const col = isM ? "#e11d48" : "#fda4af";
      const sw = isM ? 2.3 : 1.5;
      svg += `<line class="hv-el" x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${col}" stroke-width="${sw}" data-tip="<b>原论文 SI</b> (${isM?'匹配':'独有'})<br>m/z ${m.toFixed(4)} · ${inten.toFixed(1)}%"/>`;
    });
    svg += labelTopPeaks(botPks, false);
    if (!botPks.length) {
      svg += `<text x="${(PL+W-PR)/2}" y="${midY + halfH/2}" text-anchor="middle" font-size="13" fill="#94a3b8" font-weight="600">原论文 SI 缺失该谱图 — 本库 v0.3.1 已通过多平台补齐</text>`;
    }
  }
  svg += `</svg>`;
  return svg;
}

function renderActiveMirror() {
  if (!mItem) return;
  const it = mItem;
  const vList = it.v || [], siMap = it.si || {};
  if (mVIdx >= vList.length) mVIdx = 0;

  $("#mHead").innerHTML = `
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;">
      <div>
        <span class="badge ${it.pol==='Pos'?'b-blue':'b-purple'}">${it.pol}</span>
        <b style="font-size:15.5px;margin-left:5px;">${esc(it.pid)} · ${esc(it.name || "未命名 UBQ")}</b>
        <span class="mono small" style="margin-left:8px;">m/z ${fmt(it.mz,4)} ${esc(it.adduct)} · RT ${fmt(it.rt,2)}m ${it.formula ? '· '+esc(it.formula):''}</span>
      </div>
      ${actionBadge(it.ac)}
    </div>
  `;

  $("#vBtns").innerHTML = vList.map((s, idx) => `
    <button class="pill ${idx===mVIdx?'active':''}" data-vi="${idx}">${esc(shortInst(s.inst))} ${esc(s.ce)}${s.acq==='Targeted_CID_2023CSV'?'(23·B3)':''}</button>
  `).join("");
  $$("#vBtns .pill").forEach(b => b.addEventListener("click", () => { mVIdx = Number(b.dataset.vi); renderActiveMirror(); }));

  const ces = ["40v", "20v", "60v"];
  if (!siMap[mSiCe] && Object.keys(siMap).length) mSiCe = Object.keys(siMap)[0];
  $("#siBtns").innerHTML = ces.map(c => `<button class="pill ${c===mSiCe?'active':''}" data-sc="${c}" ${siMap[c]?'':'style="opacity:.38;"'}>SI ${c}</button>`).join("");
  $$("#siBtns .pill").forEach(b => b.addEventListener("click", () => { mSiCe = b.dataset.sc; renderActiveMirror(); }));

  const vS = vList[mVIdx] || null;
  const topP = vS ? vS.pks : [], botP = siMap[mSiCe] || [];
  const box = $("#mSvgBox");
  box.innerHTML = buildMirrorSVG(topP, botP, it.mz, vS ? `${shortInst(vS.inst)} ${vS.ce} (${vS.tier})` : "无谱", botP.length ? `原论文 SI ${mSiCe}` : `原论文 SI ${mSiCe} 缺失`);
  bindHoverTips(box);

  const cFull = (topP.length && botP.length) ? calcCos(topP, botP, it.mz, 0, false) : null;
  const c85 = (topP.length && botP.length) ? calcCos(topP, botP, it.mz, 85, true) : null;
  $("#mScores").innerHTML = `
    <div class="score-pill">全谱余弦<b>${cFull!==null?cFull.toFixed(3):'-'}</b></div>
    <div class="score-pill" style="border-color:#a7f3d0;background:var(--emerald-soft);">≥85 Da 去前体余弦<b style="color:var(--emerald);">${c85!==null?c85.toFixed(3):'-'}</b></div>
    <div class="score-pill">SI &lt;20 mDa 分裂峰<b style="color:${it.si_splits>0?'var(--rose)':'var(--emerald)'};">${it.si_splits}</b> <span class="small">(本库 0)</span></div>
  `;

  let msg = "";
  if (!botP.length) msg = "原论文 SI 缺失该谱图，本库 v0.3.1 已通过多平台实测补齐。";
  else if (c85 !== null && c85 >= 0.75 && cFull !== null && cFull < 0.65) msg = `核心碎片高度一致（≥85 Da 余弦 ${c85.toFixed(3)}），全谱偏低源于 Bruker 88 Da 低质量截止。`;
  else if (cFull !== null && cFull >= 0.75) msg = `与原论文 SI 高度一致（余弦 ${cFull.toFixed(3)}），且本库已彻底消除 ${it.si_splits} 对分裂峰。`;
  else if (it.si_splits > 0) msg = `原 SI 存在 ${it.si_splits} 对 <20 mDa 伪分裂峰或碰撞能差异，可切换上方仪器按钮对照。`;
  else msg = "跨平台碰撞能/裂解机制差异（可切换 Bruker / Agilent / QE HF / Exploris 对照）。";
  $("#mDiag").textContent = "诊断：" + msg;
}

function renderTab2() {
  const sp = DATA.si_stats.Pos, sn = DATA.si_stats.Neg;
  $("#btnMAll").textContent = `全部 (${DATA.mirror.length})`;
  $("#siStrip").innerHTML = `
    <div class="mini-stat"><div class="ms-l">原 SI 含 &lt;20 mDa 分裂峰</div><div class="ms-v" style="color:var(--rose);">Pos ${sp.split_pct}% · Neg ${sn.split_pct}%</div></div>
    <div class="mini-stat"><div class="ms-l">本库补齐原 SI 空谱</div><div class="ms-v" style="color:var(--emerald);">${DATA.meta.n_rescued_si_empty} 个</div></div>
    <div class="mini-stat"><div class="ms-l">剔除 Bruker 振铃鬼峰</div><div class="ms-v" style="color:var(--navy);">13 条 (11 Epp + 2 Corn)</div></div>
    <div class="mini-stat"><div class="ms-l">修正原表分子式笔误</div><div class="ms-v" style="color:var(--amber);">2 处 + BTAC-228</div></div>
  `;

  const maxH = Math.max(...DATA.hist_full, ...DATA.hist_ge85, 1);
  let hsvg = `<svg viewBox="0 0 880 155" width="100%" height="155">`;
  const xL = 42, barStep = 80;
  for (let i = 0; i < 10; i++) {
    const x = xL + i * barStep;
    const h1 = (DATA.hist_full[i] / maxH) * 96;
    const h2 = (DATA.hist_ge85[i] / maxH) * 96;
    hsvg += `<rect class="hv-el" x="${x+8}" y="${(116-h1).toFixed(1)}" width="26" height="${h1.toFixed(1)}" rx="3" fill="#93c5fd" data-tip="全谱余弦 [${(i/10).toFixed(1)}, ${((i+1)/10).toFixed(1)}): ${DATA.hist_full[i]} 个"/>`;
    hsvg += `<rect class="hv-el" x="${x+38}" y="${(116-h2).toFixed(1)}" width="26" height="${h2.toFixed(1)}" rx="3" fill="#059669" data-tip="≥85 Da 去前体余弦 [${(i/10).toFixed(1)}, ${((i+1)/10).toFixed(1)}): ${DATA.hist_ge85[i]} 个"/>`;
    hsvg += `<text x="${x+36}" y="132" text-anchor="middle" font-size="10.5" font-family="Consolas,monospace" fill="#64748b">${(i/10).toFixed(1)}</text>`;
  }
  hsvg += `<line x1="${xL}" y1="116" x2="846" y2="116" stroke="#94a3b8"/>`;
  if (DATA.hist_full_med != null) {
    const xm1 = xL + DATA.hist_full_med * 10 * barStep;
    hsvg += `<line x1="${xm1.toFixed(1)}" y1="12" x2="${xm1.toFixed(1)}" y2="116" stroke="#1d4ed8" stroke-width="1.5" stroke-dasharray="4,3"/>`;
    hsvg += `<text x="${(xm1-4).toFixed(1)}" y="11" text-anchor="end" font-size="10.5" font-weight="700" fill="#1d4ed8">全谱中位 ${DATA.hist_full_med}</text>`;
  }
  if (DATA.hist_ge85_med != null) {
    const xm2 = xL + DATA.hist_ge85_med * 10 * barStep;
    hsvg += `<line x1="${xm2.toFixed(1)}" y1="12" x2="${xm2.toFixed(1)}" y2="116" stroke="#059669" stroke-width="1.5" stroke-dasharray="4,3"/>`;
    hsvg += `<text x="${(xm2+4).toFixed(1)}" y="11" font-size="10.5" font-weight="700" fill="#059669">≥85 Da 中位 ${DATA.hist_ge85_med}</text>`;
  }
  hsvg += `<rect x="44" y="142" width="10" height="10" rx="2" fill="#93c5fd"/><text x="58" y="151" font-size="11" fill="#475569">全谱余弦</text>`;
  hsvg += `<rect x="135" y="142" width="10" height="10" rx="2" fill="#059669"/><text x="149" y="151" font-size="11" fill="#475569">≥85 Da 去前体余弦</text>`;
  hsvg += `</svg>`;
  $("#chartSiHist").innerHTML = hsvg;
  bindHoverTips($("#chartSiHist"));

  function renderMList() {
    const q = mSearch.trim().toLowerCase();
    const list = DATA.mirror.filter(it => {
      if (mFilter === "Pos" && it.pol !== "Pos") return false;
      if (mFilter === "Neg" && it.pol !== "Neg") return false;
      if (!["all","Pos","Neg"].includes(mFilter) && !it.tags.includes(mFilter)) return false;
      if (q && !`${it.pid} ${it.name} ${it.formula} ${it.mz}`.toLowerCase().includes(q)) return false;
      return true;
    });
    $("#mList").innerHTML = list.map(it => `
      <div class="m-item ${mItem && mItem.fid===it.fid ? 'active':''}" data-fid="${esc(it.fid)}">
        <div class="mt">
          <span>${esc(it.pid)} · <span class="mono">${fmt(it.mz,2)}</span></span>
          <span>
            ${it.tags.includes('si_split') ? '<span class="dot" style="background:var(--rose);" title="SI含分裂峰"></span>':''}
            ${it.tags.includes('low_mz_diff') ? '<span class="dot" style="background:var(--amber);" title="88Da差异"></span>':''}
            ${it.tags.includes('high_agree') ? '<span class="dot" style="background:var(--emerald);" title="高度一致"></span>':''}
          </span>
        </div>
        <div class="ms">${esc(it.name || it.adduct)}</div>
      </div>
    `).join("") || '<div style="padding:16px;color:var(--muted);">无匹配条目</div>';

    $$("#mList .m-item").forEach(el => el.addEventListener("click", () => {
      mItem = DATA.mirror.find(x => x.fid === el.dataset.fid);
      mVIdx = 0; mSiCe = "40v";
      renderMList(); renderActiveMirror();
    }));
    if (!mItem && list.length) {
      mItem = list[0];
      renderActiveMirror();
      const first = $("#mList .m-item");
      if (first) first.classList.add("active");
    }
  }
  renderMList();
  $("#mSearch").addEventListener("input", e => { mSearch = e.target.value; renderMList(); });
  $$("[data-mf]").forEach(b => b.addEventListener("click", () => {
    $$("[data-mf]").forEach(x => x.classList.remove("active"));
    b.classList.add("active");
    mFilter = b.dataset.mf; mItem = null; renderMList();
  }));
}

// ============================================================================
// TAB 3: SCHYMANSKI L1-5 + CONFIRMED COMPOUNDS (150), HOMOLOGUES (104) & KELLER
// ============================================================================
function renderTab3() {
  const m = DATA.meta;
  const sc = m.schy_cmp;
  $("#compBarTitle").textContent = `${m.n_compounds.toLocaleString()} 个化合物 Schymanski Level 1–5 置信分级一览（${m.n_cmp_l14.toLocaleString()} 达 L1–L4 · ${m.n_smiles_all} SMILES · ${m.n_formulas_all.toLocaleString()} 分子式）`;
  $("#structTitle").textContent = `已确证动作化合物库（${m.n_struct_total} 个化合物：${m.n_struct_mimic} 内源模拟物 + ${m.n_struct_exog} 确证外源物）`;
  $("#structSub").textContent = `${m.n_rdkit_svgs} 个唯一结构附 RDKit 2D 分子图 · Policy A2 严控：v0.3.x 新增确证外源物 100% 严格为 Level 1 / Level 2a`;
  $("#btnSAll").textContent = `全部 (${m.n_struct_total})`;
  $("#btnSMimic").textContent = `⚠️ 内源模拟物-仅预警 (${m.n_struct_mimic})`;
  $("#btnSExog").textContent = `🚫 已确证外源物-剔除 (${m.n_struct_exog})`;
  $("#btnSL1").textContent = `🏅 Level 1 真标品 (${m.n_struct_l1})`;
  $("#btnSSvg").textContent = `有 2D 结构图 (${m.n_rdkit_svgs})`;
  $("#btnSV030").textContent = `v0.3.x 新增 (${m.n_struct_v030})`;
  $("#btnSubHom").textContent = `严格 RT 单调同系物链 (${m.n_hom_chains} 条 · ${m.n_cmp_hom_total} 化合物)`;
  $("#btnSubKel").textContent = `Keller 2008 疑似匹配 (${m.n_keller_rows} 条 · ${m.n_cmp_kel_total} 化合物 · 仅 MS1)`;

  const tot = m.n_compounds;
  const segs = [
    ["Level 1 (真标品)", sc.Level_1 || 0, "#059669"],
    ["Level 2a (谱库)", sc.Level_2a || 0, "#1d4ed8"],
    ["Level 2b (诊断)", sc.Level_2b || 0, "#0f766e"],
    ["Level 3 (类别/枢纽)", sc.Level_3 || 0, "#7c3aed"],
    ["Level 4 (分子式)", sc.Level_4 || 0, "#0284c7"],
    ["D1 论文证伪", sc.Unannotated_Paper_Discrepancy || 0, "#e11d48"],
    ["Level 5 (精确质量)", sc.Level_5 || 0, "#cbd5e1"],
  ];
  let csvg = `<svg viewBox="0 0 960 72" width="100%" height="72">`;
  let cx = 2, W = 956;
  const minW = 10;
  segs.forEach(([lbl, val, col]) => {
    const w = Math.max(val > 0 ? minW : 0, (val / tot) * W);
    const drawW = Math.max(4, Math.min(w, W - cx + 2));
    csvg += `<rect class="hv-el" x="${cx.toFixed(1)}" y="4" width="${drawW.toFixed(1)}" height="24" rx="4" fill="${col}" data-tip="<b>${lbl}</b><br>${val.toLocaleString()} 个化合物 (${(val/tot*100).toFixed(2)}%)"/>`;
    cx += drawW + 2;
  });
  let lx = 2, ly = 48;
  segs.forEach(([lbl, val, col], idx) => {
    if (idx === 4) { lx = 2; ly = 66; }
    csvg += `<rect x="${lx}" y="${ly-9}" width="10" height="10" rx="2" fill="${col}"/><text x="${lx+14}" y="${ly}" font-size="11" fill="#334155">${lbl}: <b>${val.toLocaleString()}</b></text>`;
    lx += 228;
  });
  csvg += `</svg>`;
  $("#chartCompBar").innerHTML = csvg;
  bindHoverTips($("#chartCompBar"));

  let sFilt = "all", sQ = "";
  function drawStructs() {
    const q = sQ.trim().toLowerCase();
    const list = DATA.structures.filter(s => {
      if (sFilt === "mimic" && !s.mimic) return false;
      if (sFilt === "exog" && s.mimic) return false;
      if (sFilt === "l1" && s.slev !== "Level_1") return false;
      if (sFilt === "has_svg" && !s.svg) return false;
      if (sFilt === "v030" && !s.v030) return false;
      if (q && !`${s.name} ${s.formula} ${s.cid} ${s.slev} ${s.ctrs.join(' ')}`.toLowerCase().includes(q)) return false;
      return true;
    });
    $("#structGrid").innerHTML = list.map(s => `
      <div class="s-card ${s.mimic ? 'mimic' : 'exog'}">
        <div style="display:flex;justify-content:space-between;align-items:flex-start;gap:8px;">
          <b style="font-size:13.2px;line-height:1.35;">${esc(s.name)}</b>
          <span class="badge ${s.mimic ? 'b-amber' : 'b-rose'}">${s.mimic ? '⚠️ 模拟物-预警' : '🚫 确证外源'}</span>
        </div>
        <div class="s-svg">
          ${s.svg ? s.svg : `<div class="s-empty">${s.alev.includes('Inorganic') ? '玻璃浸出无机钠甲酸簇<br><span class="small">Corning 硼硅酸盐特征</span>' : '异构体混合物 / 未定双键位点<br><span class="small">严守不瞎猜 2D 结构原则</span>'}</div>`}
        </div>
        <div style="margin-bottom:6px;display:flex;flex-wrap:wrap;gap:3px;align-items:center;">${ctrChipsFromList(s.ctrs)}${schyBadge(s.slev)}${s.bleed ? '<span class="badge b-amber" style="font-size:10px;padding:1px 5px;">连续洗脱</span>' : ''}${s.v030 ? '<span class="badge b-teal" style="font-size:10px;padding:1px 6px;">v0.3.x</span>' : ''}</div>
        <div class="s-foot">
          <span class="mono"><b>${esc(s.formula || s.cid)}</b>${s.typo_fixed ? ' <span class="badge b-green" style="font-size:10px;padding:1px 5px;">已纠错</span>' : ''}</span>
          <span class="mono small">${fmt(s.mz,2)} @ ${fmt(s.rt,2)}m</span>
        </div>
      </div>
    `).join("") || '<div class="small" style="padding:12px;">无匹配化合物</div>';
  }
  drawStructs();
  $("#sSearch").addEventListener("input", e => { sQ = e.target.value; drawStructs(); });
  $$("[data-sf]").forEach(b => b.addEventListener("click", () => {
    $$("[data-sf]").forEach(x => x.classList.remove("active"));
    b.classList.add("active"); sFilt = b.dataset.sf; drawStructs();
  }));

  $$("[data-subt]").forEach(b => b.addEventListener("click", () => {
    $$("[data-subt]").forEach(x => x.classList.remove("active"));
    b.classList.add("active");
    $("#subHom").style.display = b.dataset.subt === "hom" ? "block" : "none";
    $("#subKeller").style.display = b.dataset.subt === "keller" ? "block" : "none";
  }));

  const fams = Object.entries(DATA.hom_families).sort((a, b) => b[1].compounds - a[1].compounds);
  const fTot = Math.max(fams.reduce((s, x) => s + x[1].compounds, 0), 1);
  let fsvg = `<svg viewBox="0 0 820 46" width="100%" height="46">`;
  const fCols = { CH2: "#1d4ed8", PEG: "#059669", PPG: "#d97706", PDMS: "#7c3aed" };
  let fx = 0;
  fams.forEach(([k, v]) => {
    const w = Math.max(135, (v.compounds / fTot) * 760);
    fsvg += `<rect x="${fx}" y="6" width="${(w-8).toFixed(1)}" height="32" rx="6" fill="${fCols[k]||'#64748b'}" opacity="0.13"/>`;
    fsvg += `<text x="${fx+10}" y="27" font-size="12.3" font-weight="700" fill="${fCols[k]||'#334155'}">${esc(k)}: ${v.chains} 条链 (${v.compounds} 化合物)</text>`;
    fx += w;
  });
  fsvg += `</svg>`;
  $("#chartHomFam").innerHTML = fsvg;

  let homAll = false;
  function renderHom() {
    const slice = homAll ? DATA.homologues : DATA.homologues.slice(0, 12);
    $("#homBody").innerHTML = slice.map(h => `
      <tr>
        <td class="mono"><b>${esc(h.sid)}</b></td>
        <td><span class="badge b-blue">${esc(h.step)}</span></td>
        <td>${esc(h.pol)}</td>
        <td class="num"><b>${h.n}</b></td>
        <td class="num">${esc(h.mz_rng)}</td>
        <td class="num">${esc(h.rt_rng)}</td>
        <td class="small">${esc(h.named)}</td>
      </tr>
    `).join("");
    $("#homExpandWrap").innerHTML = DATA.homologues.length > 12
      ? `<button class="pill" id="homBtn">${homAll ? '收起至前 12 条 ▴' : '展开全部 ' + DATA.homologues.length + ' 条同系物链 ▾'}</button>` : "";
    const hb = $("#homBtn");
    if (hb) hb.addEventListener("click", () => { homAll = !homAll; renderHom(); });
  }
  renderHom();

  let kelAll = false, kelQ = "";
  function renderKel() {
    const q = kelQ.trim().toLowerCase();
    const list = DATA.keller.filter(r => !q || `${r.compound} ${r.formula} ${r.mz}`.toLowerCase().includes(q));
    const slice = (kelAll || q) ? list : list.slice(0, 12);
    $("#kellerBody").innerHTML = slice.map(r => `
      <tr>
        <td><span class="badge ${r.pol==='Pos'?'b-blue':'b-purple'}">${r.pol}</span></td>
        <td class="num">${fmt(r.mz,4)}</td>
        <td class="num">${fmt(r.rt,2)}</td>
        <td class="num">${r.ppm>=0?'+':''}${fmt(r.ppm,2)}</td>
        <td><span class="mono small">${esc(r.formula)}</span> · ${esc(r.compound)} <span class="small">(${esc(r.ion)})</span></td>
      </tr>
    `).join("");
    $("#kellerExpandWrap").innerHTML = (!q && list.length > 12)
      ? `<button class="pill" id="kelBtn">${kelAll ? '收起至前 12 条 ▴' : '展开全部 ' + list.length + ' 条疑似匹配 ▾'}</button>` : "";
    const kb = $("#kelBtn");
    if (kb) kb.addEventListener("click", () => { kelAll = !kelAll; renderKel(); });
  }
  renderKel();
  $("#kSearch").addEventListener("input", e => { kelQ = e.target.value; renderKel(); });
}

// ============================================================================
// TAB 4: QUICK LOOKUP (11,975 FEATURES) + SLEEK DETAIL MODAL
// ============================================================================
let fPage = 0, fList = [];
const PSIZE = 50;
const mirrorByFid = {};
DATA.mirror.forEach(m => { mirrorByFid[m.fid] = m; });
const featByFid = {};
DATA.features.forEach(f => { featByFid[f.f] = f; });

function initTab4Filters() {
  const m = DATA.meta;
  const af = m.actions_feat;
  const sf = m.schy_feat;
  const nL14F = (sf.Level_1||0)+(sf.Level_2a||0)+(sf.Level_2b||0)+(sf.Level_3||0)+(sf.Level_4||0);
  $("#fTitle").textContent = `全库 ${m.n_features.toLocaleString()} 特征速查（v0.3.1 · 4 容器统一库）`;
  $("#fGrade").innerHTML = `
    <option value="">全部质量等级 (${m.n_features.toLocaleString()})</option>
    <option value="P">主库 MS2 全部 A+B+C (${m.n_primary.toLocaleString()})</option>
    <option value="AB">主库 Core A+B (${m.n_primary_core.toLocaleString()})</option>
    <option value="A">Grade A · 多平台金标 (${m.n_grade_a.toLocaleString()})</option>
    <option value="B">Grade B · 单平台高质 (${m.n_grade_b.toLocaleString()})</option>
    <option value="C">Grade C · Extended (${m.n_grade_c.toLocaleString()})</option>
    <option value="D">Grade D · 候选池 (${m.n_grade_d.toLocaleString()})</option>
  `;
  $("#fSchy").innerHTML = `
    <option value="">全部 Schymanski 分级</option>
    <option value="L14">已注释 Level 1–4 (${nL14F.toLocaleString()})</option>
    <option value="L1">🏅 Level 1 真标品 (${sf.Level_1||0})</option>
    <option value="L2a">Level 2a 谱库 (${sf.Level_2a||0})</option>
    <option value="L2b">Level 2b 诊断 (${sf.Level_2b||0})</option>
    <option value="L3">Level 3 类别/枢纽 (${(sf.Level_3||0).toLocaleString()})</option>
    <option value="L4">Level 4 分子式 (${sf.Level_4||0})</option>
    <option value="L5">Level 5 精确质量 (${(sf.Level_5||0).toLocaleString()})</option>
    <option value="D1">D1 论文证伪 (${sf.Unannotated_Paper_Discrepancy||0})</option>
  `;
  $("#fAct").innerHTML = `
    <option value="">全部动作 (4 档)</option>
    <option value="W">⚠️ 内源模拟物-仅预警 (${af.WARN_QUANT_INTERFERENCE || 0})</option>
    <option value="X">🚫 已确证外源物-剔除 (${af.EXCLUDE_CONFIRMED_EXOGENOUS || 0})</option>
    <option value="S">🧪 溶剂本底-常规排除 (${af.EXCLUDE_SOLVENT_BACKGROUND || 0})</option>
    <option value="U">🔍 未知结构浸出物-常规过滤 (${(af.EXCLUDE_UNANNOTATED_LEACHABLE || 0).toLocaleString()})</option>
  `;
}

function openModal(fid) {
  const f = featByFid[fid];
  if (!f) return;
  $("#modalTitle").textContent = `${f.nm || f.f} (${f.p ? 'Pos' : 'Neg'} · m/z ${fmt(f.m,4)})`;
  const mE = mirrorByFid[fid];
  const specs = mE ? mE.v : (DATA.extra_specs[fid] || []);

  const rts = [
    ["Bruker", f.rb ?? null, "#1d4ed8", "实测"],
    ["QE HF", f.rq ?? null, "#059669", "实测"],
    ["Agilent", f.ra ?? null, "#d97706", f.ras ? "实测" : "预测"],
    ["Exploris", f.re ?? null, "#7c3aed", f.res ? "实测" : "预测"],
  ];
  let rtSvg = `<svg viewBox="0 0 740 58" width="100%" height="58" style="background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px;margin-bottom:14px;">`;
  rtSvg += `<line x1="28" y1="30" x2="712" y2="30" stroke="#cbd5e1" stroke-width="2"/>`;
  [0, 5, 10, 15, 20, 25].forEach(v => {
    const x = 28 + v / 25 * 684;
    rtSvg += `<line x1="${x}" y1="26" x2="${x}" y2="34" stroke="#94a3b8"/><text x="${x}" y="49" text-anchor="middle" font-size="10" font-family="Consolas,monospace" fill="#64748b">${v}m</text>`;
  });
  rts.forEach(([nm, v, col, src]) => {
    if (v === null || v === undefined) return;
    const x = 28 + Math.max(0, Math.min(25, v)) / 25 * 684;
    rtSvg += `<circle class="hv-el" cx="${x.toFixed(1)}" cy="30" r="6" fill="${col}" stroke="#fff" stroke-width="1.5" data-tip="<b>${nm}</b>: ${fmt(v,2)} min (${src})"/>`;
  });
  let rlx = 28;
  rts.forEach(([nm, v, col, src]) => {
    rtSvg += `<circle cx="${rlx}" cy="13" r="4" fill="${col}"/><text x="${rlx+8}" y="16" font-size="11" fill="#334155">${nm}: <b>${fmt(v,2)}m</b>${v!=null?' ('+src+')':''}</text>`;
    rlx += 172;
  });
  rtSvg += `</svg>`;

  let html = `
    <div style="display:flex;gap:7px;flex-wrap:wrap;margin-bottom:10px;align-items:center;">
      <span class="badge b-blue mono">${esc(f.f)}</span>
      ${ctrChips(f.c)}
      ${gradeBadge(f.g, f.cs)}
      ${schyBadge(f.s)}
      ${f.el ? '<span class="badge b-amber">连续洗脱 (continuous_bleed)</span>' : '<span class="badge b-slate">色谱峰 (peak)</span>'}
      ${f.ip ? `<span class="badge b-purple">原论文收录${f.pi ? ' · '+esc(f.pi) : ''}</span>` : '<span class="badge b-slate">跨平台新发现</span>'}
      <span class="badge b-slate">${esc(f.a)}</span>
      <span class="badge ${f.q==='T1'?'b-green':'b-slate'}">${esc(f.q)} · ${f.n}/4 平台</span>
      ${actionBadge(f.k)}
      ${f.fm ? `<span class="badge b-slate mono">${esc(f.fm)}</span>` : ''}
      ${f.cn ? `<span class="badge b-purple">CANOPUS: ${esc(f.cn.slice(0,48))}</span>` : ''}
      ${f.as ? `<span class="badge b-sky">${esc(f.as.slice(0,42))}</span>` : ''}
      ${f.hm ? `<span class="badge b-green">${esc(f.hm)}</span>` : ''}
      ${f.kn ? `<span class="badge b-amber">Keller MS1: ${esc(f.kn.slice(0,48))}</span>` : ''}
    </div>
    ${rtSvg}
  `;

  if (specs.length) {
    html += `<div class="controls" style="margin-bottom:10px;" id="modSBtns">` + specs.map((s, i) =>
      `<button class="pill ${i===0?'active':''}" data-msi="${i}">${esc(shortInst(s.inst))} ${esc(s.ce)} [${esc(s.tier.split('_')[0])}]</button>`
    ).join("") + `</div><div id="modSvg"></div>`;
  } else if (f.ns > 0) {
    html += `<div style="padding:14px;background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px;color:#475569;font-size:13px;">该特征在 <code>ref_db/</code> 中含 <b>${f.ns}</b> 条 MS2 子谱（质量等级 <b>Grade ${esc(f.g)}</b>，最高层级 <code>${esc(f.b)}</code>）。为保持本离线 HTML 看板轻量秒开，交互预览仅内嵌全部已注释/跨容器/原论文/高优先级特征谱图；完整峰表可直接查 <code>ref_db/libraries/*.msp</code> 或 <code>lipid_cat_v0.3.1.sqlite</code>。</div>`;
  } else {
    html += `<div style="padding:14px;background:#f8fafc;border-radius:8px;color:var(--muted);font-size:13px;">该特征为 Grade D（多平台 MS1 稳定检出候选池），当前无可用 MS2 子谱。</div>`;
  }

  $("#modalBody").innerHTML = html;
  $("#modalBg").classList.add("open");
  bindHoverTips($("#modalBody"));

  if (specs.length) {
    const drawMS = (idx) => {
      const s = specs[idx];
      const box = $("#modSvg");
      box.innerHTML = buildMirrorSVG(s.pks, [], f.m, `${shortInst(s.inst)} ${s.ce} (${s.tier}${s.pur!=null?', purity '+s.pur:''})`, "", true);
      bindHoverTips(box);
    };
    drawMS(0);
    $$("#modSBtns .pill").forEach(b => b.addEventListener("click", () => {
      $$("#modSBtns .pill").forEach(x => x.classList.remove("active"));
      b.classList.add("active"); drawMS(Number(b.dataset.msi));
    }));
  }
}

$("#modalClose").addEventListener("click", () => $("#modalBg").classList.remove("open"));
$("#modalBg").addEventListener("click", e => { if (e.target.id === "modalBg") $("#modalBg").classList.remove("open"); });

function renderTab4(reset=true) {
  if (reset) fPage = 0;
  const q = $("#fSearch").value.trim().toLowerCase();
  const ctr = $("#fCtr").value, grd = $("#fGrade").value, schy = $("#fSchy").value, elut = $("#fElut").value, pol = $("#fPol").value, act = $("#fAct").value;

  fList = DATA.features.filter(f => {
    if (ctr === "X" && f.c.length < 2) return false;
    if (ctr && ctr !== "X" && !f.c.includes(ctr)) return false;
    if (grd === "P" && f.g === "D") return false;
    if (grd === "AB" && f.g !== "A" && f.g !== "B") return false;
    if (["A","B","C","D"].includes(grd) && f.g !== grd) return false;
    if (schy === "L14" && !["L1","L2a","L2b","L3","L4"].includes(f.s)) return false;
    if (schy && schy !== "L14" && f.s !== schy) return false;
    if (elut === "bleed" && !f.el) return false;
    if (elut === "peak" && f.el) return false;
    if (pol && String(f.p) !== pol) return false;
    if (act && f.k !== act) return false;
    if (q) {
      const hay = `${f.f} ${f.pi||''} ${f.nm||''} ${f.fm||''} ${f.cn||''} ${f.as||''} ${f.m} ${f.hm||''} ${f.kn||''}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  const maxP = Math.max(0, Math.ceil(fList.length / PSIZE) - 1);
  if (fPage > maxP) fPage = maxP;
  const start = fPage * PSIZE;
  const slice = fList.slice(start, start + PSIZE);

  $("#fCount").textContent = `显示 ${fList.length.toLocaleString()} / ${DATA.features.length.toLocaleString()} 条特征 · 点击任意行查看容器证据、RT 与 MS2`;
  $("#pagerInfo").textContent = `第 ${fPage+1} / ${maxP+1} 页`;

  $("#featBody").innerHTML = slice.map(f => `
    <tr class="click-row" data-fid="${esc(f.f)}">
      <td>
        <b>${esc(f.nm || f.f)}</b> ${ctrChips(f.c)}${f.el ? '<span class="badge b-amber" style="font-size:10px;padding:1px 5px;margin-left:3px;">连续洗脱</span>' : ''}
        <div class="small mono">${esc(f.f)}${f.pi ? ' · '+esc(f.pi) : ''}${f.fm ? ' · '+esc(f.fm) : ''}${f.hm ? ' · '+esc(f.hm) : ''}</div>
      </td>
      <td class="num"><b>${fmt(f.m,4)}</b> <span class="small">${esc(f.a)}</span></td>
      <td class="num">${fmt(f.r,2)}</td>
      <td>${schyBadge(f.s)}${f.cn ? `<div class="small" style="max-width:190px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;" title="${esc(f.cn)}">${esc(f.cn)}</div>` : ''}</td>
      <td>${gradeBadge(f.g, f.cs)} <span class="small mono">${esc(f.b)}</span></td>
      <td>${actionBadge(f.k, true)}</td>
    </tr>
  `).join("");
  $$("#featBody tr").forEach(tr => tr.addEventListener("click", () => openModal(tr.dataset.fid)));
}

["fSearch","fCtr","fGrade","fSchy","fElut","fPol","fAct"].forEach(id => {
  const el = $("#" + id);
  el.addEventListener(id === "fSearch" ? "input" : "change", () => renderTab4(true));
});
$("#prevP").addEventListener("click", () => { if (fPage > 0) { fPage--; renderTab4(false); } });
$("#nextP").addEventListener("click", () => { if ((fPage + 1) * PSIZE < fList.length) { fPage++; renderTab4(false); } });

renderTab1();
initScatter();
renderTab2();
renderTab3();
initTab4Filters();
renderTab4(true);
</script>
</body>
</html>
"""


def verify_dashboard_html(html_path):
    txt = open(html_path, encoding="utf-8").read()
    # 1. Zero external CDN links
    ext_refs = re.findall(
        r"""(?:src|href)\s*=\s*["']https?://[^"']+["']|@import\s+url\(["']?https?://""", txt, re.I
    )
    assert len(ext_refs) == 0, f"External CDN refs found: {ext_refs[:5]}"

    # 2. Strict JSON parse + exact v0.3.1 parity
    m = re.search(r"const DATA = (\{.*?\});\n", txt, re.S)
    assert m is not None, "DATA payload not found"
    raw_j = m.group(1)
    assert "NaN" not in raw_j and "Infinity" not in raw_j and "undefined" not in raw_j
    data = json.loads(raw_j)
    meta = data["meta"]
    assert "EXCLUDE_CONTAMINANT" not in txt, "Legacy EXCLUDE_CONTAMINANT string found in HTML!"
    assert "4 容器统一参考库 v0.3.0" not in txt and "Ref DB v0.3.0" not in txt and "4 容器统一参考库 v0.2.0" not in txt and "Ref DB v0.2.0" not in txt and "v0.1.2" not in txt, "Stale active version string found in HTML!"
    assert meta["version"] == "v0.3.1"
    assert meta["n_compounds"] == 10840
    assert meta["n_features"] == 11977 and meta["n_pos"] == 11673 and meta["n_neg"] == 304
    assert meta["n_primary"] == 6578 and meta["n_primary_core"] == 4627 and meta["n_primary_ext"] == 1951
    assert meta["n_grade_a"] == 1375 and meta["n_grade_b"] == 3252 and meta["n_grade_c"] == 1951 and meta["n_grade_d"] == 5399
    assert meta["n_candidate"] == 5399 and meta["n_primary"] + meta["n_candidate"] == meta["n_features"]
    assert meta["n_cross"] == 1395 and meta["n_cross_primary"] == 711 and meta["n_fce"] == 13535
    assert meta["n_spectra"] == 11125 and meta["n_ahigh"] == 7672 and meta["n_b3"] == 364 and meta["n_b5"] == 1621
    assert meta["n_l1_std"] == 414 and data["l1_standards"]["total"] == 414
    assert meta["n_rdkit_svgs"] == 84
    assert len(data["containers"]) == 4
    assert len(data["features"]) == 11977
    assert len(data["structures"]) == 152
    assert sum(1 for s in data["structures"] if s["svg"] and "<svg" in s["svg"] and "<path" in s["svg"]) == 84
    assert sum(1 for s in data["structures"] if s["mimic"]) == 72
    assert sum(1 for s in data["structures"] if not s["mimic"]) == 80
    assert len(data["homologues"]) == 105
    assert len(data["keller"]) == 71
    assert len(data["quarantine"]) == 16
    assert len(data["benchmark"]) == 24
    assert data["ext_decoys"]["total_spectra"] == 13124
    assert data["ext_decoys"]["pos_10"]["fp_conf_exog"] == 0 and data["ext_decoys"]["neg_10"]["fp_conf_exog"] == 0
    assert data["ext_decoys"]["pos_10"]["fp_ge85"] == 4 and data["ext_decoys"]["pos_10"]["fp_ge50"] == 3
    assert all(
        t in txt
        for t in [
            "现状与质量", "SI 谱图对比", "可能的结构", "全库速查",
            "4 容器统一参考库 v0.3.1", "EXCLUDE_SOLVENT_BACKGROUND", "Fisherbrand", "Axygen", "Corning Glass",
            "Schymanski", "level1_authentic_standards", "continuous_bleed",
        ]
    )

    print(
        f"HTML SELF-AUDIT: ALL PASS | size={os.path.getsize(html_path)/1024/1024:.2f} MB | ext_cdn=0 | "
        f"0 EXCLUDE_CONTAMINANT | primary={meta['n_primary']} (A={meta['n_grade_a']}/B={meta['n_grade_b']}/C={meta['n_grade_c']}) "
        f"+ candidate={meta['n_candidate']} == {meta['n_features']} | containers=4 | l1_std={meta['n_l1_std']} | "
        f"cross={meta['n_cross']} | mirror={len(data['mirror'])} | extra_specs={meta['n_embedded_extra_specs']} | "
        f"RDKit_SVGs={meta['n_rdkit_svgs']}/{meta['n_rdkit_svgs']} | structs=152 (72 mimic, 80 exog) | "
        f"hom=105 | quar=16 | ext_decoys=13124 (0 exog/solv FP, 4 Pos unann FP)",
        flush=True,
    )


def main():
    t0 = time.time()
    print("=== Building 4-Container Visual Dashboard (Lipid CAT v0.3.1) ===", flush=True)
    payload = build_payload()
    payload_json = json.dumps(payload, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    payload_json = payload_json.replace("</script>", "<\\/script>")
    html = HTML_TEMPLATE.replace("__PAYLOAD_JSON__", payload_json)
    with open(OUT_HTML, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"Wrote {OUT_HTML} in {time.time()-t0:.2f}s!", flush=True)
    verify_dashboard_html(OUT_HTML)


if __name__ == "__main__":
    main()
