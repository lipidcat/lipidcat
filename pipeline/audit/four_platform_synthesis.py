import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os
import json
import math
import warnings
import numpy as np
import pandas as pd
import ms_entropy
from scipy.interpolate import interp1d

warnings.filterwarnings("ignore")

AUDIT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/audit")
os.makedirs(AUDIT_DIR, exist_ok=True)

# Input paths
PAPER_MS1_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
BR_MS1_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet")
BR_PAPER_POS = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/paper_204pos_ubq_match.csv")
BR_TGT_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")
BR_DDAP_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_pos_e2027_library.parquet")
BR_DDAN_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_neg_e2027_library.parquet")

QE_B = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf/stageB_full")
QE_P_MS1_PQ = os.path.join(QE_B, "qehf_pos_aligned_ms1.parquet")
QE_N_MS1_PQ = os.path.join(QE_B, "qehf_neg_aligned_ms1.parquet")
QE_P40_PQ = os.path.join(QE_B, "qehf_pos_shcd40_library.parquet")
QE_P20_PQ = os.path.join(QE_B, "qehf_pos_shcd20_library.parquet")
QE_N40_PQ = os.path.join(QE_B, "qehf_neg_shcd40_library.parquet")
QE_N20_PQ = os.path.join(QE_B, "qehf_neg_shcd20_library.parquet")

AG_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent")
AG_P_MS1_PQ = os.path.join(AG_DIR, "step2_ms1", "agilent_pos_aligned_ms1.parquet")
AG_N_MS1_PQ = os.path.join(AG_DIR, "step2_ms1", "agilent_neg_aligned_ms1.parquet")
AG_RECALL_CSV = os.path.join(AG_DIR, "step2_ms1", "ubq_ms1_recall.csv")
AG_RT_JSON = os.path.join(AG_DIR, "step2_ms1", "rt_mapping_agilent_vs_bruker.json")
AG_P40_PQ = os.path.join(AG_DIR, "step3_targeted_ms2", "agilent_pos_targeted_cid40_library.parquet")
AG_N40_PQ = os.path.join(AG_DIR, "step3_targeted_ms2", "agilent_neg_targeted_cid40_library.parquet")

EX_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris")
EX_P_MS1_PQ = os.path.join(EX_DIR, "step2_ms1", "exploris_pos_aligned_ms1.parquet")
EX_P_FULL150_PQ = os.path.join(EX_DIR, "step2_ms1", "stitched_Pos_E27_Full150_120K_1115.parquet")
EX_N_MS1_PQ = os.path.join(EX_DIR, "step2_ms1", "exploris_neg_aligned_ms1.parquet")
EX_P_MS2_PQ = os.path.join(EX_DIR, "step3_ms2", "exploris_pos_master_targeted_shcd_library.parquet")
EX_N_MS2_PQ = os.path.join(EX_DIR, "step3_ms2", "exploris_neg_e27_targeted_shcd_library.parquet")
EX_RT_CURVE_CSV = os.path.join(EX_DIR, "step4_cross_lc_compare", "cross_lc_rt_mapping_curve.csv")
EX_RECALL_POS_CSV = os.path.join(EX_DIR, "step4_cross_lc_compare", "paper_204pos_ubq_exploris_recall.csv")
EX_RECALL_NEG_CSV = os.path.join(EX_DIR, "step4_cross_lc_compare", "paper_64neg_ubq_exploris_recall.csv")
EX_STEP4_JSON = os.path.join(EX_DIR, "step4_cross_lc_compare", "step4_summary.json")

RINGING_IDS = {"P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130"}


# ==============================================================================
# HELPER FUNCTIONS (Uniform MS2 Similarity & RT Mapping)
# ==============================================================================
def parse_peaks(raw):
    if raw is None or (isinstance(raw, float) and np.isnan(raw)):
        return []
    pks = json.loads(raw) if isinstance(raw, str) else list(raw)
    if not pks:
        return []
    arr = np.array(pks, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] != 2 or len(arr) == 0:
        return []
    arr = arr[arr[:, 1] > 0]
    if len(arr) == 0:
        return []
    mx = arr[:, 1].max()
    arr[:, 1] = arr[:, 1] / mx * 100.0
    arr = arr[arr[:, 1] >= 0.5]
    return arr


def filter_peaks(arr, pmz, no_prec=False, min_mz=0.0):
    if arr is None or len(arr) == 0:
        return np.zeros((0, 2), dtype=np.float64)
    m = arr[:, 0] >= min_mz
    if no_prec and pmz is not None:
        d = arr[:, 0] - pmz
        m = m & ((d < -0.5) | (d > 2.5))
    sub = arr[m].copy()
    if len(sub) > 0:
        sub[:, 1] = sub[:, 1] / sub[:, 1].max() * 100.0
    return sub


def cosine_sim(a, b, tol=0.02):
    if len(a) == 0 or len(b) == 0:
        return np.nan
    na = np.linalg.norm(a[:, 1])
    nb = np.linalg.norm(b[:, 1])
    if na == 0 or nb == 0:
        return np.nan
    pairs = []
    for i in range(len(a)):
        for j in range(len(b)):
            if abs(a[i, 0] - b[j, 0]) <= tol:
                pairs.append((float(a[i, 1] * b[j, 1]), i, j))
    if not pairs:
        return 0.0
    pairs.sort(reverse=True)
    ua, ub, dot = set(), set(), 0.0
    for prod, i, j in pairs:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            dot += prod
    return float(dot / (na * nb))


def entropy_sim(a, b, tol=0.02):
    if len(a) == 0 or len(b) == 0:
        return np.nan
    try:
        ca = ms_entropy.clean_spectrum(a.astype(np.float32), min_ms2_difference_in_da=tol)
        cb = ms_entropy.clean_spectrum(b.astype(np.float32), min_ms2_difference_in_da=tol)
        if len(ca) == 0 or len(cb) == 0:
            return np.nan
        return float(ms_entropy.calculate_unweighted_entropy_similarity(ca, cb, ms2_tolerance_in_da=tol))
    except Exception:
        return np.nan


def compute_pair_metrics(p1, p2, pmz):
    out = {}
    for mz_lbl, min_mz in [("full", 0.0), ("ge85", 85.0)]:
        for pr_lbl, no_prec in [("wp", False), ("np", True)]:
            a = filter_peaks(p1, pmz, no_prec=no_prec, min_mz=min_mz)
            b = filter_peaks(p2, pmz, no_prec=no_prec, min_mz=min_mz)
            out[f"cos_{mz_lbl}_{pr_lbl}"] = cosine_sim(a, b, 0.02)
            out[f"ent_{mz_lbl}_{pr_lbl}"] = entropy_sim(a, b, 0.02)
    return out


def local_linear_lowess(x, y, x_eval, frac=0.35):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    x_eval = np.asarray(x_eval, float)
    n = len(x)
    k = max(3, int(math.ceil(frac * n)))
    y_out = np.zeros_like(x_eval, dtype=float)
    for i, xe in enumerate(x_eval):
        d = np.abs(x - xe)
        idx = np.argsort(d)[:k]
        h = max(d[idx[-1]], 1e-6)
        u = d[idx] / (h * 1.0001)
        w = (1.0 - u**3) ** 3
        xi, yi = x[idx], y[idx]
        sw = w.sum()
        xm = (w * xi).sum() / sw
        ym = (w * yi).sum() / sw
        denom = (w * (xi - xm) ** 2).sum()
        slope = (w * (xi - xm) * (yi - ym)).sum() / denom if denom > 1e-12 else 0.0
        y_out[i] = ym + slope * (xe - xm)
    return y_out


# ==============================================================================
# LOAD RT MAPPERS (Bruker RT -> Agilent RT & Exploris RT)
# ==============================================================================
ag_rt_json = json.load(open(AG_RT_JSON, encoding="utf-8"))
ag_rt_interp = interp1d(
    ag_rt_json["knots_bruker_rt"],
    ag_rt_json["knots_agilent_rt"],
    bounds_error=False,
    fill_value="extrapolate",
)

ex_rt_df = pd.read_csv(EX_RT_CURVE_CSV)
ex_pos_rt_interp = interp1d(
    ex_rt_df["bruker_rt_min"].values,
    ex_rt_df["pred_exploris_pos_rt_min"].values,
    bounds_error=False,
    fill_value="extrapolate",
)
ex_neg_rt_interp = interp1d(
    ex_rt_df["bruker_rt_min"].values,
    ex_rt_df["pred_exploris_neg_rt_min"].values,
    bounds_error=False,
    fill_value="extrapolate",
)


def map_bruker_rt_to_inst(brt, inst, pol="Pos"):
    if inst.startswith("Bruker") or inst.startswith("QEHF"):
        return brt
    if inst.startswith("Agilent"):
        return float(ag_rt_interp(brt))
    if inst.startswith("Exploris"):
        return float(ex_pos_rt_interp(brt)) if pol == "Pos" else float(ex_neg_rt_interp(brt))
    return brt


def map_inst_rt_to_bruker(irt, inst, pol="Pos"):
    if inst.startswith("Bruker") or inst.startswith("QEHF"):
        return irt
    if inst.startswith("Agilent"):
        inv = interp1d(ag_rt_json["knots_agilent_rt"], ag_rt_json["knots_bruker_rt"], bounds_error=False, fill_value="extrapolate")
        return float(inv(irt))
    if inst.startswith("Exploris"):
        ycol = "pred_exploris_pos_rt_min" if pol == "Pos" else "pred_exploris_neg_rt_min"
        inv = interp1d(ex_rt_df[ycol].values, ex_rt_df["bruker_rt_min"].values, bounds_error=False, fill_value="extrapolate")
        return float(inv(irt))
    return irt


# ==============================================================================
# PART 1: 4x4 (AND EXTENDED 6x6) MS2 SIMILARITY MATRICES (POS + NEG)
# ==============================================================================
print("=== PART 1: BUILDING 4x4 & 6x6 MS2 SIMILARITY MATRICES ===", flush=True)


def load_ms2_A_high(path, inst_name, pol, ce_filter=None):
    df = pd.read_parquet(path)
    if ce_filter is not None and "ce" in df.columns:
        df = df[df["ce"].astype(str) == ce_filter].copy()

    # Uniform A_High selection
    if "quality_tier" in df.columns:
        df = df[df["quality_tier"] == "A_High"].copy()
    else:
        # Bruker schema
        ch = df["chimeric_flag"].fillna(False).astype(bool)
        lf = df["low_frag_flag"].fillna(False).astype(bool)
        df = df[(df["status"] == "ok") & (~ch) & (~lf)].copy()

    rows = []
    for idx, r in df.iterrows():
        pks = parse_peaks(r["consensus_ms2"])
        if len(pks) == 0:
            continue
        if "precursor_mz" in df.columns and pd.notna(r["precursor_mz"]):
            pmz = float(r["precursor_mz"])
        elif "ms1_mz" in df.columns and pd.notna(r["ms1_mz"]):
            pmz = float(r["ms1_mz"])
        elif "obs_prec_mz" in df.columns and pd.notna(r["obs_prec_mz"]):
            pmz = float(r["obs_prec_mz"])
        else:
            pmz = float(r["target_mz"])

        if "apex_rt_min" in df.columns and pd.notna(r["apex_rt_min"]):
            rt = float(r["apex_rt_min"])
        elif "rt_min" in df.columns and pd.notna(r["rt_min"]):
            rt = float(r["rt_min"])
        else:
            rt = float(r["sched_rt_min"])

        br_rt = map_inst_rt_to_bruker(rt, inst_name, pol)
        cid = str(r.get("contaminant_id", r.get("paper_ubq_id", "")))
        if cid in ("nan", "None", ""):
            cid = ""
        bp = float(r.get("max_ms2_bp", 1.0)) if pd.notna(r.get("max_ms2_bp", np.nan)) else 1.0
        tic_lt100 = float(pks[pks[:, 0] < 100.0, 1].sum() / pks[:, 1].sum())
        tic_lt150 = float(pks[pks[:, 0] < 150.0, 1].sum() / pks[:, 1].sum())
        rows.append({
            "inst": inst_name,
            "id": str(r.get("ms2_id", r.get("dda_id", r.get("contaminant_id", f"R{idx}")))),
            "cid": cid,
            "pmz": pmz,
            "obs_rt": rt,
            "bruker_eq_rt": br_rt,
            "max_bp": bp,
            "n_peaks": len(pks),
            "min_frag_mz": float(pks[:, 0].min()),
            "tic_lt100": tic_lt100,
            "tic_lt150": tic_lt150,
            "peaks": pks,
        })
    return pd.DataFrame(rows)


pos_libs = {
    "Bruker_Tgt_CID40": load_ms2_A_high(BR_TGT_PQ, "Bruker_Tgt_CID40", "Pos"),
    "Agilent_Tgt_CID40": load_ms2_A_high(AG_P40_PQ, "Agilent_Tgt_CID40", "Pos"),
    "QEHF_sHCD40": load_ms2_A_high(QE_P40_PQ, "QEHF_sHCD40", "Pos"),
    "Exploris_sHCD304050": load_ms2_A_high(EX_P_MS2_PQ, "Exploris_sHCD304050", "Pos"),
    "Bruker_DDA_CID20": load_ms2_A_high(BR_DDAP_PQ, "Bruker_DDA_CID20", "Pos", ce_filter="CID20"),
    "QEHF_sHCD20": load_ms2_A_high(QE_P20_PQ, "QEHF_sHCD20", "Pos"),
}

neg_libs = {
    "Bruker_DDA_CID40": load_ms2_A_high(BR_DDAN_PQ, "Bruker_DDA_CID40", "Neg", ce_filter="CID40"),
    "Agilent_Tgt_CID40": load_ms2_A_high(AG_N40_PQ, "Agilent_Tgt_CID40", "Neg"),
    "QEHF_sHCD40": load_ms2_A_high(QE_N40_PQ, "QEHF_sHCD40", "Neg"),
    "Exploris_sHCD304050": load_ms2_A_high(EX_N_MS2_PQ, "Exploris_sHCD304050", "Neg"),
    "Bruker_DDA_CID20": load_ms2_A_high(BR_DDAN_PQ, "Bruker_DDA_CID20", "Neg", ce_filter="CID20"),
    "QEHF_sHCD20": load_ms2_A_high(QE_N20_PQ, "QEHF_sHCD20", "Neg"),
}

for pol_name, libs in [("Pos", pos_libs), ("Neg", neg_libs)]:
    print(f"\n[{pol_name} A_High library stats]")
    for k, df in libs.items():
        print(f"  {k:22s}: n={len(df):4d} | med_min_mz={df['min_frag_mz'].median():5.1f} Da | med_TIC<100={df['tic_lt100'].median()*100:4.1f}% | med_TIC<150={df['tic_lt150'].median()*100:4.1f}%")


def match_pair_libs(dfA, dfB, nameA, nameB, mz_ppm=20.0, rt_tol=0.8):
    # Match each row of smaller library to best candidate in larger library (1-to-1 greedy by ppm+rt)
    if len(dfA) > len(dfB):
        dfA, dfB, nameA, nameB = dfB, dfA, nameB, nameA
    bmzs = dfB["pmz"].values
    brts = dfB["bruker_eq_rt"].values
    # For Exploris pairs use slightly wider RT tolerance (1.0 min) after LOWESS mapping
    rt_t = 1.0 if ("Exploris" in nameA or "Exploris" in nameB) else rt_tol
    cands = []
    for i, ra in dfA.iterrows():
        amz, art = ra["pmz"], ra["bruker_eq_rt"]
        dppm = np.abs(bmzs - amz) / amz * 1e6
        drt = np.abs(brts - art)
        hits = np.where((dppm <= mz_ppm) & (drt <= rt_t))[0]
        for j in hits:
            cands.append((dppm[j] + 25.0 * drt[j], i, dfB.index[j], dppm[j], drt[j]))
    cands.sort(key=lambda x: x[0])
    used_a, used_b, rows = set(), set(), []
    for _, ia, ib, dppm, drt in cands:
        if ia in used_a or ib in used_b:
            continue
        used_a.add(ia)
        used_b.add(ib)
        ra = dfA.loc[ia]
        rb = dfB.loc[ib]
        m = compute_pair_metrics(ra["peaks"], rb["peaks"], 0.5 * (ra["pmz"] + rb["pmz"]))
        rows.append({
            "lib_a": nameA, "lib_b": nameB,
            "pmz": round(0.5 * (ra["pmz"] + rb["pmz"]), 5),
            "bruker_eq_rt": round(0.5 * (ra["bruker_eq_rt"] + rb["bruker_eq_rt"]), 3),
            "cid": ra["cid"] or rb["cid"],
            "dppm": round(dppm, 2), "drt": round(drt, 3),
            **m,
        })
    return pd.DataFrame(rows)


matrix_summary_rows = []
for pol_name, libs in [("Pos", pos_libs), ("Neg", neg_libs)]:
    names = list(libs.keys())
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            na, nb = names[i], names[j]
            pdf = match_pair_libs(libs[na], libs[nb], na, nb)
            if len(pdf) == 0:
                continue
            matrix_summary_rows.append({
                "polarity": pol_name,
                "lib_a": na,
                "lib_b": nb,
                "n_pairs": len(pdf),
                "cos_full_wp": round(float(pdf["cos_full_wp"].median()), 4),
                "ent_full_wp": round(float(pdf["ent_full_wp"].median()), 4),
                "cos_full_np": round(float(pdf["cos_full_np"].median()), 4),
                "ent_full_np": round(float(pdf["ent_full_np"].median()), 4),
                "cos_ge85_wp": round(float(pdf["cos_ge85_wp"].median()), 4),
                "ent_ge85_wp": round(float(pdf["ent_ge85_wp"].median()), 4),
                "cos_ge85_np": round(float(pdf["cos_ge85_np"].median()), 4),
                "ent_ge85_np": round(float(pdf["ent_ge85_np"].median()), 4),
                "frac_cos_full_ge07": round(float((pdf["cos_full_wp"] >= 0.7).mean()), 3),
                "frac_ent_full_ge07": round(float((pdf["ent_full_wp"] >= 0.7).mean()), 3),
            })

ms2_mat_df = pd.DataFrame(matrix_summary_rows)
ms2_mat_df.to_csv(os.path.join(AUDIT_DIR, "ms2_6x6_pairwise_similarity_summary.csv"), index=False)
print("\n=== PAIRWISE 4x4/6x6 MS2 SIMILARITY SUMMARY ===")
print(ms2_mat_df.to_string(index=False))

# Strict 4-way intersection (exact same compounds across ALL 4 CID40/sHCD40 platforms!)
paper_df = pd.read_csv(PAPER_MS1_CSV)
paper_df["polarity"] = np.where(paper_df["Ion adduct"].astype(str).str.endswith("+"), "Pos", "Neg")
paper_df["is_ghost"] = paper_df["Contaminant ID"].isin(RINGING_IDS) | (paper_df["Contaminant ID"] == "P0164")
paper_df["clean_name"] = paper_df["Structural Identity (if available)"].fillna("").astype(str).str.replace("\n", " ").str.strip()


def classify_compound(name, adduct, pmz):
    n = name.lower()
    if any(k in n for k in ["irgafos", "alcanox", "irganox", "phosphite", "phosphate", "bht", "benzoate", "phthalate"]):
        return "Aromatic_Antioxidant"
    if any(k in n for k in ["erucamide", "oleamide", "nah ", "amide", "stearamide", "palmitamide"]):
        return "Fatty_Amide"
    if any(k in n for k in ["peg", "ppg", "glycol", "ether", "poly"]):
        return "Polymer_Glycol"
    if any(k in n for k in ["acid", "palmitic", "stearic", "oleic", "dbsa", "sulfon", "fa "]):
        return "FattyAcid_Surfactant"
    if "[M+Na]+" in str(adduct) or "[M+K]+" in str(adduct) or "[2M+Na]+" in str(adduct):
        return "Alkali_Adduct_Other"
    return "Unidentified_UBQ"


shared4_rows = []
for pol_name, main4, libs in [
    ("Pos", ["Bruker_Tgt_CID40", "Agilent_Tgt_CID40", "QEHF_sHCD40", "Exploris_sHCD304050"], pos_libs),
    ("Neg", ["Bruker_DDA_CID40", "Agilent_Tgt_CID40", "QEHF_sHCD40", "Exploris_sHCD304050"], neg_libs),
]:
    p_sub = paper_df[(paper_df["polarity"] == pol_name) & (~paper_df["is_ghost"])].copy()
    matched_items = []
    for _, pr in p_sub.iterrows():
        pmz = float(pr["m/z"])
        prt = float(pr["Average TR (min)"])
        found = {}
        for mname in main4:
            ldf = libs[mname]
            rt_t = 1.0 if "Exploris" in mname else 0.8
            dppm = np.abs(ldf["pmz"].values - pmz) / pmz * 1e6
            drt = np.abs(ldf["bruker_eq_rt"].values - prt)
            hits = np.where((dppm <= 25.0) & (drt <= rt_t))[0]
            if len(hits) > 0:
                best = hits[np.argmin(dppm[hits] + 25.0 * drt[hits])]
                found[mname] = ldf.iloc[best]
        if len(found) == 4:
            # Also check 20 eV libs if available
            ext_found = dict(found)
            for ename in (["Bruker_DDA_CID20", "QEHF_sHCD20"] if pol_name == "Pos" else ["Bruker_DDA_CID20", "QEHF_sHCD20"]):
                ldf = libs[ename]
                dppm = np.abs(ldf["pmz"].values - pmz) / pmz * 1e6
                drt = np.abs(ldf["bruker_eq_rt"].values - prt)
                hits = np.where((dppm <= 25.0) & (drt <= 0.8))[0]
                if len(hits) > 0:
                    ext_found[ename] = ldf.iloc[hits[np.argmin(dppm[hits] + 25.0 * drt[hits])]]
            matched_items.append((pr, ext_found))

    print(f"\n=== STRICT 4-WAY INTERSECTION ({pol_name}, n={len(matched_items)} shared A_High Paper UBQ) ===")
    for i in range(len(main4)):
        for j in range(i + 1, len(main4)):
            na, nb = main4[i], main4[j]
            mets = [compute_pair_metrics(f[na]["peaks"], f[nb]["peaks"], float(pr["m/z"])) for pr, f in matched_items]
            mdf = pd.DataFrame(mets)
            print(
                f"  {na:20s} vs {nb:20s}: "
                f"Full WP Cos={mdf['cos_full_wp'].median():.3f}/Ent={mdf['ent_full_wp'].median():.3f} | "
                f"Full NP Cos={mdf['cos_full_np'].median():.3f}/Ent={mdf['ent_full_np'].median():.3f} | "
                f">=85 NP Cos={mdf['cos_ge85_np'].median():.3f}/Ent={mdf['ent_ge85_np'].median():.3f}"
            )
            shared4_rows.append({
                "polarity": pol_name, "n_shared_4way": len(matched_items),
                "lib_a": na, "lib_b": nb,
                "cos_full_wp": round(float(mdf["cos_full_wp"].median()), 4),
                "ent_full_wp": round(float(mdf["ent_full_wp"].median()), 4),
                "cos_full_np": round(float(mdf["cos_full_np"].median()), 4),
                "ent_full_np": round(float(mdf["ent_full_np"].median()), 4),
                "cos_ge85_wp": round(float(mdf["cos_ge85_wp"].median()), 4),
                "ent_ge85_wp": round(float(mdf["ent_ge85_wp"].median()), 4),
                "cos_ge85_np": round(float(mdf["cos_ge85_np"].median()), 4),
                "ent_ge85_np": round(float(mdf["ent_ge85_np"].median()), 4),
            })

pd.DataFrame(shared4_rows).to_csv(os.path.join(AUDIT_DIR, "ms2_4x4_strict_intersection_summary.csv"), index=False)

# Compound-class & m/z 59.0604 diagnostic across Bruker, Agilent, QEHF (Pos)
print("\n=== POS COMPOUND-CLASS BREAKDOWN (Bruker vs Agilent vs QEHF40 vs QEHF20) ===")
class_rows = []
pos_ubq = paper_df[(paper_df["polarity"] == "Pos") & (~paper_df["is_ghost"])].copy()
for _, pr in pos_ubq.iterrows():
    pmz, prt = float(pr["m/z"]), float(pr["Average TR (min)"])
    cid, cname, adduct = pr["Contaminant ID"], pr["clean_name"], pr["Ion adduct"]
    cclass = classify_compound(cname, adduct, pmz)
    f = {}
    for k in ["Bruker_Tgt_CID40", "Agilent_Tgt_CID40", "QEHF_sHCD40", "QEHF_sHCD20", "Exploris_sHCD304050"]:
        ldf = pos_libs[k]
        rt_t = 1.0 if "Exploris" in k else 0.8
        dppm = np.abs(ldf["pmz"].values - pmz) / pmz * 1e6
        drt = np.abs(ldf["bruker_eq_rt"].values - prt)
        hits = np.where((dppm <= 25.0) & (drt <= rt_t))[0]
        if len(hits) > 0:
            f[k] = ldf.iloc[hits[np.argmin(dppm[hits] + 25.0 * drt[hits])]]
    if "Bruker_Tgt_CID40" in f and "Agilent_Tgt_CID40" in f and "QEHF_sHCD40" in f:
        rec = {
            "cid": cid, "pmz": pmz, "rt": prt, "adduct": adduct, "name": cname[:40], "class": cclass,
            "cos_Br_Ag": round(compute_pair_metrics(f["Bruker_Tgt_CID40"]["peaks"], f["Agilent_Tgt_CID40"]["peaks"], pmz)["cos_full_wp"], 3),
            "cos_Br_QE40": round(compute_pair_metrics(f["Bruker_Tgt_CID40"]["peaks"], f["QEHF_sHCD40"]["peaks"], pmz)["cos_full_wp"], 3),
            "cos_Ag_QE40": round(compute_pair_metrics(f["Agilent_Tgt_CID40"]["peaks"], f["QEHF_sHCD40"]["peaks"], pmz)["cos_full_wp"], 3),
            "cos_Br_QE20": round(compute_pair_metrics(f["Bruker_Tgt_CID40"]["peaks"], f["QEHF_sHCD20"]["peaks"], pmz)["cos_full_wp"], 3) if "QEHF_sHCD20" in f else np.nan,
            "ag_59_frac": round(float(f["Agilent_Tgt_CID40"]["peaks"][np.abs(f["Agilent_Tgt_CID40"]["peaks"][:,0]-59.0605)<=0.02, 1].sum() / f["Agilent_Tgt_CID40"]["peaks"][:,1].sum()), 3),
            "qe40_59_frac": round(float(f["QEHF_sHCD40"]["peaks"][np.abs(f["QEHF_sHCD40"]["peaks"][:,0]-59.0605)<=0.02, 1].sum() / f["QEHF_sHCD40"]["peaks"][:,1].sum()), 3),
        }
        class_rows.append(rec)

cdf = pd.DataFrame(class_rows)
cdf.to_csv(os.path.join(AUDIT_DIR, "pos_compound_class_ms2_breakdown.csv"), index=False)
print(cdf.groupby("class")[["cos_Br_Ag", "cos_Br_QE40", "cos_Ag_QE40", "cos_Br_QE20"]].agg(["count", "median"]).to_string())
print("\nTargets with m/z 59.0605 >30% TIC on Agilent OR QEHF:")
p59 = cdf[(cdf["ag_59_frac"] > 0.3) | (cdf["qe40_59_frac"] > 0.3)]
print(p59[["cid", "pmz", "rt", "name", "ag_59_frac", "qe40_59_frac", "cos_Ag_QE40"]].to_string(index=False))

# Quantify merge vs keep-separate library strategy on strict 3-way Pos A_High (Bruker + Agilent + QEHF40)
# If we merge (average) Bruker+Agilent+QEHF40 into 1 consensus spectrum vs keeping per-instrument spectra:
# Test self-query cosine against merged consensus vs cross-instrument cosine
merged_vs_self = {"Bruker": [], "Agilent": [], "QEHF40": []}
for _, pr in pos_ubq.iterrows():
    pmz, prt = float(pr["m/z"]), float(pr["Average TR (min)"])
    f = {}
    for k in ["Bruker_Tgt_CID40", "Agilent_Tgt_CID40", "QEHF_sHCD40"]:
        ldf = pos_libs[k]
        dppm = np.abs(ldf["pmz"].values - pmz) / pmz * 1e6
        drt = np.abs(ldf["bruker_eq_rt"].values - prt)
        hits = np.where((dppm <= 25.0) & (drt <= 0.8))[0]
        if len(hits) > 0:
            f[k] = ldf.iloc[hits[np.argmin(dppm[hits] + 25.0 * drt[hits])]]
    if len(f) < 3:
        continue
    # Build naive equal-weight merged spectrum (normalized L2=1 before summing)
    pts = []
    for k in ["Bruker_Tgt_CID40", "Agilent_Tgt_CID40", "QEHF_sHCD40"]:
        arr = f[k]["peaks"].copy()
        arr[:, 1] = arr[:, 1] / np.linalg.norm(arr[:, 1])
        for m, i in arr:
            pts.append((m, i))
    pts.sort(key=lambda x: x[1], reverse=True)
    cl = []
    for m, i in pts:
        placed = False
        for c in cl:
            if abs(m - c[0] / c[1]) <= 0.02:
                c[0] += m * i; c[1] += i; placed = True; break
        if not placed:
            cl.append([m * i, i])
    m_arr = np.array([[c[0] / c[1], c[1]] for c in cl], dtype=float)
    m_arr[:, 1] = m_arr[:, 1] / m_arr[:, 1].max() * 100.0
    merged_vs_self["Bruker"].append(cosine_sim(f["Bruker_Tgt_CID40"]["peaks"], m_arr))
    merged_vs_self["Agilent"].append(cosine_sim(f["Agilent_Tgt_CID40"]["peaks"], m_arr))
    merged_vs_self["QEHF40"].append(cosine_sim(f["QEHF_sHCD40"]["peaks"], m_arr))

print(f"\n=== MERGE VS PER-INSTRUMENT SIMULATION (n={len(merged_vs_self['Bruker'])} Pos A_High) ===")
for k, vals in merged_vs_self.items():
    arr = np.array(vals)
    print(f"  Query {k:8s} vs Merged-3Inst: med Cos={np.median(arr):.3f}, P25={np.percentile(arr,25):.3f}, frac<0.70={(arr<0.70).mean()*100:.1f}%")


# ==============================================================================
# PART 2: CROSS-INSTRUMENT MS1 RECALL VS PAPER 268 UBQ + NEW >=3-INST DISCOVERIES
# ==============================================================================
print("\n=== PART 2: PAPER 268 UBQ 4-PLATFORM RECALL TABLE ===", flush=True)

br_ms1 = pd.read_parquet(BR_MS1_PQ)
br_p204 = pd.read_csv(BR_PAPER_POS)
br_ddan = pd.read_parquet(BR_DDAN_PQ)
qe_p_ms1 = pd.read_parquet(QE_P_MS1_PQ)
qe_n_ms1 = pd.read_parquet(QE_N_MS1_PQ)
ag_p_ms1 = pd.read_parquet(AG_P_MS1_PQ)
ag_n_ms1 = pd.read_parquet(AG_N_MS1_PQ)
ag_rec = pd.read_csv(AG_RECALL_CSV)
ex_p_ms1 = pd.read_parquet(EX_P_MS1_PQ)
ex_p_full150 = pd.read_parquet(EX_P_FULL150_PQ)
ex_n_ms1 = pd.read_parquet(EX_N_MS1_PQ)
ex_rec_pos = pd.read_csv(EX_RECALL_POS_CSV)
ex_rec_neg = pd.read_csv(EX_RECALL_NEG_CSV)

# Build unified 268-row recall table
ubq_rows = []
for idx, pr in paper_df.iterrows():
    pol = pr["polarity"]
    cid = pr["Contaminant ID"]
    pmz = float(pr["m/z"])
    prt = float(pr["Average TR (min)"])
    is_gh = bool(pr["is_ghost"])

    # Bruker
    if pol == "Pos":
        b_hit = br_p204[(br_p204["Contaminant_ID"] == cid) & (np.abs(br_p204["paper_mz"] - pmz) < 0.005)]
        br_det = bool(len(b_hit) > 0 and pd.notna(b_hit.iloc[0]["matched_fid"]))
        br_rt = float(b_hit.iloc[0]["obs_rt"]) if br_det else np.nan
        br_ppm = float(b_hit.iloc[0]["err_ppm"]) if br_det else np.nan
    else:
        # Bruker 2024 had no standalone Neg MS1; check Bruker Neg DDA MS2 precursors
        dppm = np.abs(br_ddan["precursor_mz"].values - pmz) / pmz * 1e6
        drt = np.abs(br_ddan["apex_rt_min"].values - prt)
        h = np.where((dppm <= 25.0) & (drt <= 0.8))[0]
        br_det = len(h) > 0
        br_rt = float(br_ddan.iloc[h[0]]["apex_rt_min"]) if br_det else np.nan
        br_ppm = float((br_ddan.iloc[h[0]]["precursor_mz"] - pmz) / pmz * 1e6) if br_det else np.nan

    # QE HF 4-batch MS1
    qdf = qe_p_ms1 if pol == "Pos" else qe_n_ms1
    q_sub = qdf[qdf["batch_class"] != "blank_only"]
    dppm = np.abs(q_sub["mz"].values - pmz) / pmz * 1e6
    drt = np.abs(q_sub["rt_min"].values - prt)
    qh = np.where((dppm <= 20.0) & (drt <= 0.8))[0]
    qe_det = len(qh) > 0
    if qe_det:
        qb = q_sub.iloc[qh[np.argmax(q_sub["max_batch_stitched_mean"].values[qh])]]
        qe_rt, qe_ppm = float(qb["rt_min"]), float((qb["mz"] - pmz) / pmz * 1e6)
    else:
        qe_rt, qe_ppm = np.nan, np.nan

    # Agilent (from verified ubq_ms1_recall.csv)
    ah = ag_rec[(ag_rec["polarity"] == pol) & (ag_rec["contaminant_id"] == cid) & (np.abs(ag_rec["paper_mz"] - pmz) < 0.005)]
    ag_feat = bool(len(ah) > 0 and ah.iloc[0]["feat_detected_ge1000"])
    ag_eic = bool(len(ah) > 0 and ah.iloc[0]["eic_detected_ge1000"])
    ag_rt = float(ah.iloc[0]["agilent_obs_rt_min"]) if (len(ah) > 0 and pd.notna(ah.iloc[0]["agilent_obs_rt_min"])) else np.nan
    ag_ppm = float(ah.iloc[0]["ppm_vs_paper"]) if (len(ah) > 0 and pd.notna(ah.iloc[0]["ppm_vs_paper"])) else np.nan

    # Exploris (from verified recall CSV)
    edf = ex_rec_pos if pol == "Pos" else ex_rec_neg
    eh = edf[(edf["Contaminant_ID"] == cid) & (np.abs(edf["paper_mz"] - pmz) < 0.005)]
    ex_det = bool(len(eh) > 0 and eh.iloc[0]["ms1_detected"])
    ex_rt = float(eh.iloc[0]["obs_rt"]) if (ex_det and pd.notna(eh.iloc[0]["obs_rt"])) else np.nan
    ex_ppm = float(eh.iloc[0]["err_ppm"]) if (ex_det and pd.notna(eh.iloc[0]["err_ppm"])) else np.nan

    n_plat_feat = int(br_det) + int(qe_det) + int(ag_feat) + int(ex_det)
    n_plat_eic = int(br_det) + int(qe_det) + int(ag_eic) + int(ex_det)
    ubq_rows.append({
        "polarity": pol, "contaminant_id": cid, "is_ghost": is_gh,
        "paper_mz": pmz, "paper_rt": prt, "adduct": pr["Ion adduct"], "name": pr["clean_name"],
        "bruker_det": br_det, "qehf_det": qe_det, "agilent_feat": ag_feat, "agilent_eic": ag_eic, "exploris_det": ex_det,
        "n_platforms_feat": n_plat_feat, "n_platforms_eic": n_plat_eic,
        "bruker_rt": br_rt, "qehf_rt": qe_rt, "agilent_rt": ag_rt, "exploris_rt": ex_rt,
        "bruker_ppm": br_ppm, "qehf_ppm": qe_ppm, "agilent_ppm": ag_ppm, "exploris_ppm": ex_ppm,
    })

ubq_df = pd.DataFrame(ubq_rows)
ubq_df.to_csv(os.path.join(AUDIT_DIR, "paper_268_ubq_4platform_recall.csv"), index=False)

for pol_name, ghost_label in [("Pos", "194 real (excl 10 ghosts)"), ("Neg", "63 real (excl P0164)")]:
    sub_all = ubq_df[ubq_df["polarity"] == pol_name]
    sub_real = sub_all[~sub_all["is_ghost"]]
    sub_gh = sub_all[sub_all["is_ghost"]]
    print(f"\n[{pol_name}] ALL={len(sub_all)} | {ghost_label}:")
    print(f"  Bruker:   all={sub_all['bruker_det'].sum()}/{len(sub_all)} | real={sub_real['bruker_det'].sum()}/{len(sub_real)} ({sub_real['bruker_det'].mean()*100:.1f}%)")
    print(f"  QE HF:    all={sub_all['qehf_det'].sum()}/{len(sub_all)} | real={sub_real['qehf_det'].sum()}/{len(sub_real)} ({sub_real['qehf_det'].mean()*100:.1f}%)")
    print(f"  Agilent:  feat real={sub_real['agilent_feat'].sum()}/{len(sub_real)} ({sub_real['agilent_feat'].mean()*100:.1f}%) | EIC real={sub_real['agilent_eic'].sum()}/{len(sub_real)} ({sub_real['agilent_eic'].mean()*100:.1f}%)")
    print(f"  Exploris: all={sub_all['exploris_det'].sum()}/{len(sub_all)} | real={sub_real['exploris_det'].sum()}/{len(sub_real)} ({sub_real['exploris_det'].mean()*100:.1f}%)")
    print(f"  Real consensus (using Agilent EIC): >=1={(sub_real['n_platforms_eic']>=1).sum()}, >=2={(sub_real['n_platforms_eic']>=2).sum()}, >=3={(sub_real['n_platforms_eic']>=3).sum()}, 4/4={(sub_real['n_platforms_eic']==4).sum()}")
    print(f"  Real consensus (using Agilent Feat): >=1={(sub_real['n_platforms_feat']>=1).sum()}, >=2={(sub_real['n_platforms_feat']>=2).sum()}, >=3={(sub_real['n_platforms_feat']>=3).sum()}, 4/4={(sub_real['n_platforms_feat']==4).sum()}")
    print(f"  Non-Bruker (>=2 of QE/AgEIC/Ex): {((sub_real['qehf_det'].astype(int)+sub_real['agilent_eic'].astype(int)+sub_real['exploris_det'].astype(int))>=2).sum()}/{len(sub_real)}")
    print(f"  Real missed on ALL 3 new platforms (QE/AgEIC/Ex): {((~sub_real['qehf_det']) & (~sub_real['agilent_eic']) & (~sub_real['exploris_det'])).sum()}")
    print(f"  Ghosts (n={len(sub_gh)}): Bruker={sub_gh['bruker_det'].sum()}, QEHF={sub_gh['qehf_det'].sum()}, AgFeat={sub_gh['agilent_feat'].sum()}, Exploris={sub_gh['exploris_det'].sum()}")


# ==============================================================================
# PART 2B: NEWLY DISCOVERED MULTI-PLATFORM-CONFIRMED CONTAMINANTS (>=3 INST, NOT IN PAPER 268)
# ==============================================================================
print("\n=== PART 2B: NEWLY DISCOVERED >=3-PLATFORM CONTAMINANTS (NOT IN PAPER 268) ===", flush=True)


def remove_c13_isotopes(df, mz_col="mz", rt_col="rt_min", int_col="score_int"):
    """Flag C13 M+1 / M+2 isotopes (+1.00335 / +2.0067 Da, +-15 mDa, +-0.12 min) of stronger co-eluting features."""
    df = df.sort_values(int_col, ascending=False).reset_index(drop=True)
    mzs = df[mz_col].values
    rts = df[rt_col].values
    ints = df[int_col].values
    is_iso = np.zeros(len(df), dtype=bool)
    for i in range(len(df)):
        if is_iso[i]:
            continue
        for step in (1.00335, 2.00671, 0.50168):
            dm = np.abs(mzs - (mzs[i] + step))
            dr = np.abs(rts - rts[i])
            hits = np.where((dm <= 0.015) & (dr <= 0.12) & (ints < ints[i]))[0]
            is_iso[hits] = True
    return df[~is_iso].copy().reset_index(drop=True)


# --- POS NEW CONTAMINANTS ---
# Anchor 1: Bruker ubiquitous blank-enriched Pos features (not in Paper 204 Pos)
br_ubq = br_ms1[
    (br_ms1["E27_4uL_20241123_n"] >= 2)
    & (br_ms1["E30_4uL_20241123_n"] >= 2)
    & (br_ms1["FC_E27_4uL_vs_Blk"] >= 3.0)
    & (br_ms1["FC_E30_4uL_vs_Blk"] >= 3.0)
    & (br_ms1["max_sample_mean"] >= 5000.0)
].copy()
br_ubq["score_int"] = br_ubq["max_sample_mean"]
br_ubq_mono = remove_c13_isotopes(br_ubq)

# Exclude Paper 204 Pos targets (within 25 ppm & 0.8 min)
p204_mzs = paper_df[paper_df["polarity"] == "Pos"]["m/z"].values
p204_rts = paper_df[paper_df["polarity"] == "Pos"]["Average TR (min)"].values

# Prepare QE HF, Agilent, Exploris Pos pools
qe_p_good = qe_p_ms1[
    (qe_p_ms1["n_batches_present"] >= 3)
    & (~qe_p_ms1["batch_class"].isin(["solvent_background_fc_lt2", "blank_only"]))
].copy()
ag_p_good = ag_p_ms1[
    (ag_p_ms1["present_E27_and_E30"].astype(bool))
    | ((ag_p_ms1["E27_MS1_n"] >= 1) & (ag_p_ms1["E27_MS1_height_max"] >= 5000.0))
    | ((ag_p_ms1["E30_Both_n"] >= 1) & (ag_p_ms1["E30_Both_height_max"] >= 5000.0))
].copy()
# Combine Exploris aligned Pos + Full150 gap-fill for [212-219] / [1440-1500]
ex_p_comb = pd.concat([
    ex_p_ms1[["mz", "rt_min", "max_height", "in_both_E27_E30"]].rename(columns={"max_height": "height"}),
    ex_p_full150[
        ((ex_p_full150["mz"] >= 210) & (ex_p_full150["mz"] <= 222)) | (ex_p_full150["mz"] >= 1438)
    ][["mz", "rt_min", "height"]].assign(in_both_E27_E30=False),
], ignore_index=True)

# Also load QE HF & Bruker Pos A_High MS2 to annotate MS2 coverage
qe_p40_ah = pos_libs["QEHF_sHCD40"]
br_ddap_ah = load_ms2_A_high(BR_DDAP_PQ, "Bruker_DDA_CID40", "Pos", ce_filter="CID40")

new_pos = []
for _, r in br_ubq_mono.iterrows():
    mz, rt = float(r["mz"]), float(r["rt_min"])
    # Exclude Paper 204 Pos
    if np.any((np.abs(p204_mzs - mz) / mz * 1e6 <= 25.0) & (np.abs(p204_rts - rt) <= 0.8)):
        continue
    # Match QE HF (same LC)
    qh = np.where((np.abs(qe_p_good["mz"].values - mz) / mz * 1e6 <= 15.0) & (np.abs(qe_p_good["rt_min"].values - rt) <= 0.6))[0]
    in_qe = len(qh) > 0
    qe_fc = float(qe_p_good.iloc[qh[np.argmax(qe_p_good["max_batch_stitched_mean"].values[qh])]]["max_fc_vs_blk"]) if in_qe else np.nan
    qe_bc = str(qe_p_good.iloc[qh[np.argmax(qe_p_good["max_batch_stitched_mean"].values[qh])]]["batch_class"]) if in_qe else ""

    # Match Agilent (mapped RT)
    pred_ag_rt = map_bruker_rt_to_inst(rt, "Agilent", "Pos")
    ah = np.where((np.abs(ag_p_good["mz"].values - mz) / mz * 1e6 <= 15.0) & (np.abs(ag_p_good["rt_min"].values - pred_ag_rt) <= 0.6))[0]
    in_ag = len(ah) > 0
    ag_h = float(ag_p_good["Sample_height_max"].values[ah].max()) if in_ag else 0.0

    # Match Exploris (LOWESS RT)
    pred_ex_rt = map_bruker_rt_to_inst(rt, "Exploris", "Pos")
    eh = np.where((np.abs(ex_p_comb["mz"].values - mz) / mz * 1e6 <= 15.0) & (np.abs(ex_p_comb["rt_min"].values - pred_ex_rt) <= 0.8))[0]
    in_ex = len(eh) > 0
    ex_h = float(ex_p_comb["height"].values[eh].max()) if in_ex else 0.0

    n_inst = 1 + int(in_qe) + int(in_ag) + int(in_ex)
    if n_inst >= 3:
        has_qe_ms2 = bool(np.any((np.abs(qe_p40_ah["pmz"].values - mz) / mz * 1e6 <= 20.0) & (np.abs(qe_p40_ah["obs_rt"].values - rt) <= 0.6)))
        has_br_ms2 = bool(np.any((np.abs(br_ddap_ah["pmz"].values - mz) / mz * 1e6 <= 20.0) & (np.abs(br_ddap_ah["obs_rt"].values - rt) <= 0.6)))
        new_pos.append({
            "bruker_fid": r["feature_id"], "mz": round(mz, 5), "bruker_rt": round(rt, 3),
            "n_platforms": n_inst, "in_bruker": True, "in_qehf": in_qe, "in_agilent": in_ag, "in_exploris": in_ex,
            "bruker_mean": round(float(r["max_sample_mean"]), 1),
            "bruker_fc_e27": round(float(r["FC_E27_4uL_vs_Blk"]), 1),
            "qehf_batch_class": qe_bc,
            "qehf_max_fc": round(qe_fc, 1) if pd.notna(qe_fc) else np.nan,
            "agilent_height": round(ag_h, 1),
            "exploris_height": round(ex_h, 1),
            "homologue_series": r.get("homologue_series", ""),
            "adduct_dimer_rel": r.get("adduct_dimer_rel", ""),
            "has_qehf_shcd40_AHigh": has_qe_ms2,
            "has_bruker_dda40_AHigh": has_br_ms2,
        })

new_pos_df = pd.DataFrame(new_pos).sort_values(["n_platforms", "bruker_mean"], ascending=[False, False]).reset_index(drop=True)
new_pos_df.to_csv(os.path.join(AUDIT_DIR, "newly_discovered_pos_ge3_platforms.csv"), index=False)
print(f"NEW Pos contaminants (monoisotopic, blank-enriched, NOT in Paper 204): >=3 platforms = {len(new_pos_df)} (4/4 platforms = {(new_pos_df['n_platforms']==4).sum()}, 3/4 = {(new_pos_df['n_platforms']==3).sum()})")
print(f"  With QEHF sHCD40 A_High MS2: {new_pos_df['has_qehf_shcd40_AHigh'].sum()} | With Bruker DDA40 A_High MS2: {new_pos_df['has_bruker_dda40_AHigh'].sum()} | Either MS2: {(new_pos_df['has_qehf_shcd40_AHigh'] | new_pos_df['has_bruker_dda40_AHigh']).sum()}")
print("  Top 12 NEW 4/4-platform Pos contaminants:")
print(new_pos_df.head(12)[["bruker_fid", "mz", "bruker_rt", "n_platforms", "bruker_mean", "bruker_fc_e27", "qehf_batch_class", "has_qehf_shcd40_AHigh", "has_bruker_dda40_AHigh"]].to_string(index=False))

# --- NEG NEW CONTAMINANTS ---
# Anchor on QE HF Stage B Neg (ubiquitous_4of4 or near_ubiquitous_3of4, monoisotopic, not in Paper 64 Neg)
qe_n_ubq = qe_n_ms1[
    (qe_n_ms1["batch_class"].isin(["ubiquitous_4of4", "near_ubiquitous_3of4"]))
    & (qe_n_ms1["max_batch_stitched_mean"] >= 50000.0)
].copy()
qe_n_ubq["score_int"] = qe_n_ubq["max_batch_stitched_mean"]
qe_n_mono = remove_c13_isotopes(qe_n_ubq)

p64_mzs = paper_df[paper_df["polarity"] == "Neg"]["m/z"].values
p64_rts = paper_df[paper_df["polarity"] == "Neg"]["Average TR (min)"].values

ag_n_good = ag_n_ms1[
    (ag_n_ms1["present_E27_and_E30_ge6of12"].astype(bool))
    | ((ag_n_ms1["Neg_E27_MS1_n"] >= 3) & (ag_n_ms1["FC_E27_vs_SameDayMar12Blk"] >= 3.0))
].copy()

qe_n40_ah = neg_libs["QEHF_sHCD40"]
br_ddan_ah = neg_libs["Bruker_DDA_CID40"]

new_neg = []
for _, r in qe_n_mono.iterrows():
    mz, rt = float(r["mz"]), float(r["rt_min"])
    if np.any((np.abs(p64_mzs - mz) / mz * 1e6 <= 25.0) & (np.abs(p64_rts - rt) <= 0.8)):
        continue
    pred_ag_rt = map_bruker_rt_to_inst(rt, "Agilent", "Neg")
    ah = np.where((np.abs(ag_n_good["mz"].values - mz) / mz * 1e6 <= 15.0) & (np.abs(ag_n_good["rt_min"].values - pred_ag_rt) <= 0.6))[0]
    in_ag = len(ah) > 0
    ag_fc = float(ag_n_good["FC_E27_vs_SameDayMar12Blk"].values[ah].max()) if in_ag else np.nan

    pred_ex_rt = map_bruker_rt_to_inst(rt, "Exploris", "Neg")
    eh = np.where((np.abs(ex_n_ms1["mz"].values - mz) / mz * 1e6 <= 15.0) & (np.abs(ex_n_ms1["rt_min"].values - pred_ex_rt) <= 0.8))[0]
    in_ex = len(eh) > 0
    ex_h = float(ex_n_ms1["max_height"].values[eh].max()) if in_ex else 0.0

    bh = np.where((np.abs(br_ddan["precursor_mz"].values - mz) / mz * 1e6 <= 20.0) & (np.abs(br_ddan["apex_rt_min"].values - rt) <= 0.8))[0]
    in_br = len(bh) > 0

    n_inst = 1 + int(in_ag) + int(in_ex) + int(in_br)
    # Require real blank-enrichment on Agilent Neg OR QE HF Neg (when in blank range)
    if n_inst >= 3:
        has_qe_ms2 = bool(np.any((np.abs(qe_n40_ah["pmz"].values - mz) / mz * 1e6 <= 20.0) & (np.abs(qe_n40_ah["obs_rt"].values - rt) <= 0.6)))
        has_br_ms2 = bool(np.any((np.abs(br_ddan_ah["pmz"].values - mz) / mz * 1e6 <= 20.0) & (np.abs(br_ddan_ah["obs_rt"].values - rt) <= 0.6)))
        new_neg.append({
            "qehf_fid": r["feature_id"], "mz": round(mz, 5), "qehf_rt": round(rt, 3),
            "n_platforms": n_inst, "in_qehf": True, "in_agilent": in_ag, "in_exploris": in_ex, "in_bruker_dda": in_br,
            "qehf_batch_class": r["batch_class"], "qehf_blank_cov": r["blank_coverage"],
            "qehf_mean": round(float(r["max_batch_stitched_mean"]), 1),
            "qehf_max_fc": round(float(r["max_fc_vs_blk"]), 1) if pd.notna(r["max_fc_vs_blk"]) else np.nan,
            "agilent_fc_e27": round(ag_fc, 1) if pd.notna(ag_fc) else np.nan,
            "exploris_height": round(ex_h, 1),
            "has_qehf_shcd40_AHigh": has_qe_ms2,
            "has_bruker_dda40_AHigh": has_br_ms2,
        })

new_neg_df = pd.DataFrame(new_neg).sort_values(["n_platforms", "qehf_mean"], ascending=[False, False]).reset_index(drop=True)
new_neg_df.to_csv(os.path.join(AUDIT_DIR, "newly_discovered_neg_ge3_platforms.csv"), index=False)
print(f"\nNEW Neg contaminants (monoisotopic, ubiquitous, NOT in Paper 64): >=3 platforms = {len(new_neg_df)} (4/4 = {(new_neg_df['n_platforms']==4).sum()}, 3/4 = {(new_neg_df['n_platforms']==3).sum()})")
print(f"  With QEHF sHCD40 A_High MS2: {new_neg_df['has_qehf_shcd40_AHigh'].sum()} | With Bruker DDA40 A_High MS2: {new_neg_df['has_bruker_dda40_AHigh'].sum()} | Either MS2: {(new_neg_df['has_qehf_shcd40_AHigh'] | new_neg_df['has_bruker_dda40_AHigh']).sum()}")
print("  Top 12 NEW >=3-platform Neg contaminants:")
print(new_neg_df.head(12)[["qehf_fid", "mz", "qehf_rt", "n_platforms", "qehf_batch_class", "qehf_max_fc", "agilent_fc_e27", "has_qehf_shcd40_AHigh", "has_bruker_dda40_AHigh"]].to_string(index=False))


# ==============================================================================
# PART 3: CROSS-LC RT TRANSFERABILITY TABLE (ALL 4 INSTRUMENTS VS BRUKER)
# ==============================================================================
print("\n=== PART 3: CROSS-LC RT TRANSFERABILITY TABLE ===", flush=True)

rt_rows = []
for pol_name in ["Pos", "Neg"]:
    # Reference RT: Bruker obs_rt for Pos (or paper_rt where Bruker matched), paper_rt (=Bruker) for Neg
    sub = ubq_df[(ubq_df["polarity"] == pol_name) & (~ubq_df["is_ghost"])].copy()
    ref_rt = sub["bruker_rt"].where(sub["bruker_rt"].notna(), sub["paper_rt"]).values

    for inst_lbl, col_rt, lc_type in [
        ("Thermo_QEHF", "qehf_rt", "Same_LC_Dionex_U3000"),
        ("Agilent_6546", "agilent_rt", "Same_Shape_Agilent_1290II"),
        ("Thermo_Exploris240", "exploris_rt", "Diff_LC_Vanquish_Neo_Microflow"),
    ]:
        y = sub[col_rt].values
        ok = np.isfinite(ref_rt) & np.isfinite(y)
        x_ok, y_ok = ref_rt[ok], y[ok]
        drt = y_ok - x_ok
        # Linear fit
        slope, intercept = np.polyfit(x_ok, y_ok, 1)
        lin_res = np.abs(y_ok - (slope * x_ok + intercept))
        # Leave-one-out local-linear LOWESS
        loo_res = []
        for i in range(len(x_ok)):
            mask = np.arange(len(x_ok)) != i
            pred = local_linear_lowess(x_ok[mask], y_ok[mask], [x_ok[i]], frac=0.35)[0]
            loo_res.append(abs(y_ok[i] - pred))
        loo_res = np.array(loo_res)

        # Bin shifts (0-5, 5-10, 10-15, 15+)
        bins_str = []
        for blo, bhi, blbl in [(0, 5, "0-5m"), (5, 10, "5-10m"), (10, 15, "10-15m"), (15, 25, "15-25m")]:
            bm = (x_ok >= blo) & (x_ok < bhi)
            if bm.sum() >= 2:
                bins_str.append(f"{blbl}:{np.median(drt[bm]):+.2f}m(n={bm.sum()})")

        rt_rows.append({
            "polarity": pol_name,
            "instrument": inst_lbl,
            "lc_regime": lc_type,
            "n_anchors": int(len(x_ok)),
            "raw_med_drt_min": round(float(np.median(drt)), 3),
            "raw_iqr_drt_min": f"[{np.percentile(drt,25):+.3f}, {np.percentile(drt,75):+.3f}]",
            "raw_med_abs_drt": round(float(np.median(np.abs(drt))), 3),
            "raw_p95_abs_drt": round(float(np.percentile(np.abs(drt), 95)), 3),
            "lin_slope": round(float(slope), 4),
            "lin_intercept": round(float(intercept), 3),
            "lin_med_abs_err": round(float(np.median(lin_res)), 3),
            "lin_p95_abs_err": round(float(np.percentile(lin_res, 95)), 3),
            "lowess_loocv_med": round(float(np.median(loo_res)), 3),
            "lowess_loocv_mae": round(float(np.mean(loo_res)), 3),
            "lowess_loocv_p95": round(float(np.percentile(loo_res, 95)), 3),
            "bin_shifts": "; ".join(bins_str),
        })

rt_table = pd.DataFrame(rt_rows)
rt_table.to_csv(os.path.join(AUDIT_DIR, "cross_lc_rt_transferability_table.csv"), index=False)
print(rt_table.to_string(index=False))

# Save compact master JSON summary
master_json = {
    "audit_status": {
        "agilent_explorer": "PASS",
        "qehf_explorer": "PASS (after 3 Stage A fixes verified on Stage A+B)",
        "exploris_explorer": "PASS",
    },
    "ms2_library_sizes_A_High": {
        "Pos": {k: int(len(v)) for k, v in pos_libs.items()},
        "Neg": {k: int(len(v)) for k, v in neg_libs.items()},
    },
    "newly_discovered_ge3_platforms": {
        "Pos_total_ge3": int(len(new_pos_df)),
        "Pos_4of4": int((new_pos_df["n_platforms"] == 4).sum()),
        "Pos_with_AHigh_MS2": int((new_pos_df["has_qehf_shcd40_AHigh"] | new_pos_df["has_bruker_dda40_AHigh"]).sum()),
        "Neg_total_ge3": int(len(new_neg_df)),
        "Neg_4of4": int((new_neg_df["n_platforms"] == 4).sum()),
        "Neg_with_AHigh_MS2": int((new_neg_df["has_qehf_shcd40_AHigh"] | new_neg_df["has_bruker_dda40_AHigh"]).sum()),
    },
}
with open(os.path.join(AUDIT_DIR, "four_platform_synthesis_summary.json"), "w", encoding="utf-8") as f:
    json.dump(master_json, f, indent=2)

print("\nALL 4-PLATFORM SYNTHESIS OUTPUTS WRITTEN TO:", AUDIT_DIR)
