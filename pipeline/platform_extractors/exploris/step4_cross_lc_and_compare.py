import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import sys
import glob
import json
import time
import math
import numpy as np
import pandas as pd
import ms_entropy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "readers")))
from thermo_exploris_raw_helper import open_raw, get_centroid_arrays

EXPLORIS_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris")
STEP2_DIR = os.path.join(EXPLORIS_DIR, "step2_ms1")
STEP3_DIR = os.path.join(EXPLORIS_DIR, "step3_ms2")
OUT_DIR = os.path.join(EXPLORIS_DIR, "step4_cross_lc_compare")
os.makedirs(OUT_DIR, exist_ok=True)

RAW_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Thermo_Exploris240")
PAPER_MS1_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
BRUKER_MS1_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step2_ms1/aligned_ms1_features.parquet")
BRUKER_TGT_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step3_targeted_ms2/targeted_cid40_library.parquet")
BRUKER_DDA_POS_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_pos_e2027_library.parquet")
BRUKER_DDA_NEG_PQ = str(_REPO_ROOT / "processed_data/exploration/01_bruker_eppendorf/step4_dda_ms2/dda_neg_e2027_library.parquet")
CARLOS_XLSX = str(_REPO_ROOT / "processed_data/others/Exploris240_Eppendorf_Pos_MS1_Carlos-MSDIAL-RT-Curation.xlsx")
QEHF_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/qehf")


def parse_peaks(js_str, prec_mz=None, remove_prec=False, min_mz=0.0):
    if not isinstance(js_str, str) or not js_str or js_str == "[]":
        return np.empty((0, 2), dtype=np.float64)
    pks = json.loads(js_str)
    if not pks:
        return np.empty((0, 2), dtype=np.float64)
    arr = np.asarray(pks, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] != 2:
        return np.empty((0, 2), dtype=np.float64)
    mask = (arr[:, 1] > 0) & (arr[:, 0] >= min_mz)
    if remove_prec and prec_mz is not None:
        mask &= ~((arr[:, 0] >= prec_mz - 0.5) & (arr[:, 0] <= prec_mz + 2.5))
    arr = arr[mask]
    if len(arr) == 0:
        return np.empty((0, 2), dtype=np.float64)
    # Sort by m/z
    arr = arr[np.argsort(arr[:, 0])]
    return arr


def cosine_sim(spec1, spec2, tol_da=0.02):
    if len(spec1) == 0 or len(spec2) == 0:
        return np.nan
    s1 = spec1.copy()
    s2 = spec2.copy()
    n1 = np.linalg.norm(s1[:, 1])
    n2 = np.linalg.norm(s2[:, 1])
    if n1 <= 0 or n2 <= 0:
        return np.nan
    s1[:, 1] /= n1
    s2[:, 1] /= n2

    # Greedy best-match within tol_da
    pairs = []
    j0 = 0
    for i in range(len(s1)):
        m1 = s1[i, 0]
        while j0 < len(s2) and s2[j0, 0] < m1 - tol_da:
            j0 += 1
        j = j0
        while j < len(s2) and s2[j, 0] <= m1 + tol_da:
            pairs.append((s1[i, 1] * s2[j, 1], i, j))
            j += 1
    if not pairs:
        return 0.0
    pairs.sort(key=lambda x: x[0], reverse=True)
    used1, used2 = set(), set()
    dot = 0.0
    for prod, i, j in pairs:
        if i not in used1 and j not in used2:
            used1.add(i)
            used2.add(j)
            dot += prod
    return float(min(1.0, max(0.0, dot)))


def entropy_sim(spec1, spec2, tol_da=0.02):
    if len(spec1) == 0 or len(spec2) == 0:
        return np.nan
    try:
        val = ms_entropy.calculate_unweighted_entropy_similarity(
            spec1.astype(np.float32), spec2.astype(np.float32),
            ms2_tolerance_in_da=tol_da, clean_spectra=True
        )
        return float(val)
    except Exception:
        return np.nan


def lowess_predict_one(x_train, y_train, x_query, frac=0.35):
    """Tricube-weighted local linear regression (1D LOWESS)."""
    n = len(x_train)
    k = max(4, int(math.ceil(frac * n)))
    d = np.abs(x_train - x_query)
    idx = np.argsort(d)[:k]
    dmax = max(float(d[idx[-1]]), 1e-6)
    u = np.clip(d[idx] / (dmax * 1.0001), 0.0, 1.0)
    w = (1.0 - u ** 3) ** 3
    xt = x_train[idx]
    yt = y_train[idx]
    # Weighted linear fit y = a + b*(x - x_query)
    dx = xt - x_query
    sw = np.sum(w)
    if sw <= 0:
        return float(np.interp(x_query, x_train, y_train))
    mx = np.sum(w * dx) / sw
    my = np.sum(w * yt) / sw
    sxx = np.sum(w * (dx - mx) ** 2)
    if sxx < 1e-10:
        return float(my)
    slope = np.sum(w * (dx - mx) * (yt - my)) / sxx
    # Intercept at dx=0 -> my - slope * mx
    return float(my - slope * mx)


def pava_monotonic(y):
    """Pool Adjacent Violators Algorithm for non-decreasing monotonicity."""
    blocks = [[float(v), 1] for v in y]
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][0] > blocks[i + 1][0]:
            tot_w = blocks[i][1] + blocks[i + 1][1]
            avg = (blocks[i][0] * blocks[i][1] + blocks[i + 1][0] * blocks[i + 1][1]) / tot_w
            blocks[i] = [avg, tot_w]
            blocks.pop(i + 1)
            if i > 0:
                i -= 1
        else:
            i += 1
    out = []
    for avg, w in blocks:
        out.extend([avg] * w)
    return np.asarray(out, dtype=np.float64)


class MonotonicLowess:
    def __init__(self, frac=0.35):
        self.frac = frac

    def fit(self, x, y):
        order = np.argsort(x)
        self.x = np.asarray(x[order], dtype=np.float64)
        self.y = np.asarray(y[order], dtype=np.float64)
        # Precompute dense monotonic grid for guaranteed monotone interpolation + gentle linear extrapolation
        self.grid_x = np.linspace(self.x[0], self.x[-1], 400)
        raw_gy = np.array([lowess_predict_one(self.x, self.y, q, self.frac) for q in self.grid_x])
        self.grid_y = pava_monotonic(raw_gy)
        # Boundary slopes from first/last 5% of grid
        self.slope_lo = max(0.1, (self.grid_y[15] - self.grid_y[0]) / (self.grid_x[15] - self.grid_x[0]))
        self.slope_hi = max(0.1, (self.grid_y[-1] - self.grid_y[-16]) / (self.grid_x[-1] - self.grid_x[-16]))
        return self

    def predict(self, xq):
        xq = np.asarray(xq, dtype=np.float64)
        out = np.interp(xq, self.grid_x, self.grid_y)
        lo_m = xq < self.grid_x[0]
        hi_m = xq > self.grid_x[-1]
        if np.any(lo_m):
            out[lo_m] = self.grid_y[0] + self.slope_lo * (xq[lo_m] - self.grid_x[0])
        if np.any(hi_m):
            out[hi_m] = self.grid_y[-1] + self.slope_hi * (xq[hi_m] - self.grid_x[-1])
        # Clamp extrapolated RT strictly non-negative (physical RT >= 0.0 min)
        return np.maximum(0.0, out)


class IsotonicInterp:
    def fit(self, x, y):
        order = np.argsort(x)
        self.x = np.asarray(x[order], dtype=np.float64)
        self.y = pava_monotonic(y[order])
        # Average identical x
        df = pd.DataFrame({"x": self.x, "y": self.y}).groupby("x", as_index=False)["y"].mean()
        self.x = df["x"].values
        self.y = df["y"].values
        return self

    def predict(self, xq):
        return np.interp(np.asarray(xq, dtype=np.float64), self.x, self.y)


def build_ms2_anchors_and_rt_map(pol, exp_ms2_df, ref_ms2_dfs, paper_df, exp_ms1_df):
    """
    Build ground-truth RT anchors via EXACT MASS + MS2 SIMILARITY (no RT prior!)
    against Dionex BEH C18 reference libraries (Bruker maXis II + QE HF Stage B),
    reject non-monotonic isomer swaps via robust MAD/LOO filter, deduplicate
    co-eluting adduct clusters, and evaluate strict LOOCV Monotonic LOWESS & Isotonic RT mapping.
    """
    anchor_rows = []
    for _, er in exp_ms2_df.iterrows():
        if er["quality_tier"] not in ("A_High", "B1_Chimeric"):
            continue
        emz = float(er["precursor_mz"])
        e_spec_all = parse_peaks(er["consensus_ms2"], emz, remove_prec=False, min_mz=85.0)
        e_spec_np85 = parse_peaks(er["consensus_ms2"], emz, remove_prec=True, min_mz=85.0)
        e_spec_full = parse_peaks(er["consensus_ms2"], emz, remove_prec=False, min_mz=0.0)
        if len(e_spec_full) < 2:
            continue

        best_match = None
        for bsrc, bdf in ref_ms2_dfs:
            bmz_col = "ms1_mz" if "ms1_mz" in bdf.columns else "precursor_mz"
            brt_col = "ms1_rt_min" if "ms1_rt_min" in bdf.columns else "apex_rt_min"
            bmzs = bdf[bmz_col].fillna(bdf["obs_prec_mz"] if "obs_prec_mz" in bdf.columns else bdf["precursor_mz"]).values
            brts = bdf[brt_col].fillna(bdf["apex_rt_min"]).values
            dm_ppm = np.abs(bmzs - emz) / emz * 1e6
            cands = np.where(dm_ppm <= 15.0)[0]
            for ci in cands:
                br = bdf.iloc[ci]
                if "quality_tier" in bdf.columns:
                    if br["quality_tier"] in ("C_LowSignal", "D_NoMS2"):
                        continue
                elif br.get("status", "ok") != "ok":
                    continue
                bmz_i = float(bmzs[ci])
                bspec = parse_peaks(br["consensus_ms2"], bmz_i, remove_prec=False, min_mz=0.0)
                if len(bspec) < 2:
                    continue
                bspec85 = parse_peaks(br["consensus_ms2"], bmz_i, remove_prec=False, min_mz=85.0)
                bspec_np85 = parse_peaks(br["consensus_ms2"], bmz_i, remove_prec=True, min_mz=85.0)
                cos85 = cosine_sim(e_spec_all, bspec85)
                ent85 = entropy_sim(e_spec_all, bspec85)
                cos_np85 = cosine_sim(e_spec_np85, bspec_np85) if (len(e_spec_np85) >= 2 and len(bspec_np85) >= 2) else np.nan
                ent_np85 = entropy_sim(e_spec_np85, bspec_np85) if (len(e_spec_np85) >= 2 and len(bspec_np85) >= 2) else np.nan
                cos_f = cosine_sim(e_spec_full, bspec)
                ent_f = entropy_sim(e_spec_full, bspec)
                score = np.nanmax([cos85, ent85, cos_np85, ent_np85, cos_f, ent_f])
                if not np.isnan(score) and (best_match is None or score > best_match["score"]):
                    best_match = {
                        "ref_src": bsrc,
                        "bruker_mz": bmz_i,
                        "bruker_rt": float(brts[ci]),
                        "ppm_diff": float((emz - bmz_i) / bmz_i * 1e6),
                        "cos_full": cos_f, "ent_full": ent_f,
                        "cos_ge85": cos85, "ent_ge85": ent85,
                        "cos_np_ge85": cos_np85, "ent_np_ge85": ent_np85,
                        "score": float(score),
                    }

        if best_match is None or best_match["score"] < 0.50:
            continue

        if not bool(er["sched_rt_missed_apex"]):
            exp_rt = float(er["ms1_win_rt_min"]) if pd.notna(er["ms1_win_rt_min"]) else float(er["apex_rt_min"])
            anchor_type = "MS2_OnApex"
        else:
            if best_match["score"] >= 0.65 and pd.notna(er["ms1_global_rt_min"]) and float(er["ms1_global_height"]) >= 1e6:
                exp_rt = float(er["ms1_global_rt_min"])
                anchor_type = "MS2_Carryover_GlobalMS1Apex"
            else:
                continue

        anchor_rows.append({
            "polarity": pol,
            "ms2_id": er["ms2_id"],
            "contaminant_id": er["contaminant_id"],
            "exploris_mz": emz,
            "exploris_rt": round(exp_rt, 4),
            "exploris_tier": er["quality_tier"],
            "anchor_type": anchor_type,
            **best_match,
        })

    adf = pd.DataFrame(anchor_rows)
    if len(adf) > 0:
        adf["mkey"] = adf["exploris_mz"].round(3)
        adf = adf.sort_values("score", ascending=False).drop_duplicates(["contaminant_id", "mkey"]).drop(columns=["mkey"])

    # Robust non-monotonic isomer-swap rejection:
    # Fit a robust global trend (Huber/quadratic via iterative MAD clipping) + LOO monotonic check
    adf = adf.sort_values("bruker_rt").reset_index(drop=True)
    bx_all = adf["bruker_rt"].values
    ey_all = adf["exploris_rt"].values
    inlier = np.ones(len(adf), dtype=bool)
    for _ in range(3):
        if inlier.sum() < 5:
            break
        deg = 2 if inlier.sum() >= 8 else 1
        coef = np.polyfit(bx_all[inlier], ey_all[inlier], deg)
        resid = ey_all - np.polyval(coef, bx_all)
        mad = float(np.median(np.abs(resid[inlier] - np.median(resid[inlier]))))
        thr = max(1.0, 4.0 * 1.4826 * mad)
        inlier = np.abs(resid) <= thr

    adf["is_isomer_outlier"] = ~inlier
    clean_all = adf[inlier].sort_values("bruker_rt").reset_index(drop=True)

    # Deduplicate co-eluting adducts into unique chromatographic elution clusters (0.20 min bin)
    # so 14 co-eluting Alcanox 240 adducts don't dominate LOWESS bandwidth!
    clusters = []
    for _, r in clean_all.iterrows():
        placed = False
        for c in clusters:
            if abs(r["bruker_rt"] - c["bruker_rt"]) <= 0.20 and abs(r["exploris_rt"] - c["exploris_rt"]) <= 0.20:
                c["rows"].append(r)
                c["bruker_rt"] = float(np.mean([x["bruker_rt"] for x in c["rows"]]))
                c["exploris_rt"] = float(np.mean([x["exploris_rt"] for x in c["rows"]]))
                placed = True
                break
        if not placed:
            clusters.append({"bruker_rt": float(r["bruker_rt"]), "exploris_rt": float(r["exploris_rt"]), "rows": [r]})

    cl_df = pd.DataFrame([
        {
            "cluster_id": f"{pol}_C{i+1:02d}",
            "n_ions": len(c["rows"]),
            "rep_cids": ",".join(sorted(set(x["contaminant_id"] for x in c["rows"]))[:4]),
            "bruker_rt": round(c["bruker_rt"], 4),
            "exploris_rt": round(c["exploris_rt"], 4),
            "max_ms2_score": round(max(float(x["score"]) for x in c["rows"]), 4),
        }
        for i, c in enumerate(clusters)
    ]).sort_values("bruker_rt").reset_index(drop=True)

    # Strict LOOCV on UNIQUE elution clusters (no co-eluting adduct leakage!)
    bx = cl_df["bruker_rt"].values
    ey = cl_df["exploris_rt"].values
    n = len(cl_df)
    loocv_lowess = np.zeros(n)
    loocv_iso = np.zeros(n)
    frac = 0.45 if n < 18 else 0.35
    for i in range(n):
        mask = np.ones(n, dtype=bool)
        mask[i] = False
        ml = MonotonicLowess(frac=frac).fit(bx[mask], ey[mask])
        loocv_lowess[i] = ml.predict([bx[i]])[0]
        mi = IsotonicInterp().fit(bx[mask], ey[mask])
        loocv_iso[i] = mi.predict([bx[i]])[0]

    cl_df["loocv_pred_lowess"] = np.round(loocv_lowess, 4)
    cl_df["loocv_err_lowess"] = np.round(ey - loocv_lowess, 4)
    cl_df["loocv_pred_iso"] = np.round(loocv_iso, 4)
    cl_df["loocv_err_iso"] = np.round(ey - loocv_iso, 4)

    fwd_lowess = MonotonicLowess(frac=frac).fit(bx, ey)
    inv_lowess = MonotonicLowess(frac=frac).fit(ey, bx)

    # Also annotate individual clean anchors with full-model fitted residual
    clean_all["fitted_lowess_rt"] = np.round(fwd_lowess.predict(clean_all["bruker_rt"].values), 4)
    clean_all["fitted_resid_min"] = np.round(clean_all["exploris_rt"].values - clean_all["fitted_lowess_rt"].values, 4)

    def err_stats(errs):
        ae = np.abs(errs)
        return {
            "n": int(len(errs)),
            "mae_min": round(float(np.mean(ae)), 4),
            "median_abs_min": round(float(np.median(ae)), 4),
            "rmse_min": round(float(np.sqrt(np.mean(errs ** 2))), 4),
            "p90_abs_min": round(float(np.percentile(ae, 90)), 4),
            "max_abs_min": round(float(np.max(ae)), 4),
        }

    stats = {
        "n_raw_ms2_matches": int(len(adf)),
        "n_isomer_outliers_rejected": int(adf["is_isomer_outlier"].sum()),
        "rejected_outliers": adf.loc[adf["is_isomer_outlier"], ["contaminant_id", "exploris_mz", "bruker_rt", "exploris_rt"]].to_dict("records"),
        "n_clean_anchors": int(len(clean_all)),
        "n_unique_elution_clusters": int(n),
        "bruker_rt_span_min": [round(float(bx.min()), 2), round(float(bx.max()), 2)],
        "exploris_rt_span_min": [round(float(ey.min()), 2), round(float(ey.max()), 2)],
        "loocv_lowess_clusters": err_stats(cl_df["loocv_err_lowess"].values),
        "loocv_isotonic_clusters": err_stats(cl_df["loocv_err_iso"].values),
        "loocv_lowess_interior_clusters": err_stats(cl_df["loocv_err_lowess"].values[1:-1]) if n > 4 else {},
        "loocv_lowess_by_region": {},
    }
    for rname, lo_r, hi_r in [("early_<5m", 0, 5), ("mid_5_13m", 5, 13), ("late_>13m", 13, 30)]:
        rm = (bx >= lo_r) & (bx < hi_r)
        if np.any(rm):
            stats["loocv_lowess_by_region"][rname] = err_stats(cl_df.loc[rm, "loocv_err_lowess"].values)

    return adf, clean_all, cl_df, fwd_lowess, inv_lowess, stats


def match_paper_ubq(paper_sub, pol, rt_model, aligned_ms1, full150_ms1, ms2_df):
    """Match Paper 268 UBQ subset (204 Pos or 64 Neg) to Exploris MS1 (+Full150 gap fill) & Step 3 MS2."""
    # Pre-index aligned MS1
    a_mz = aligned_ms1["mz"].values
    a_rt = aligned_ms1["rt_min"].values
    a_h = aligned_ms1["max_height"].values
    a_fid = aligned_ms1["feature_id"].values
    a_e27 = aligned_ms1["in_E27"].values
    a_e30 = aligned_ms1["in_E30"].values
    a_ord = np.argsort(a_mz)
    a_smz = a_mz[a_ord]

    # Pre-index Full150 (Pos only, for 212-219 and >1440 Da gaps!)
    if full150_ms1 is not None and len(full150_ms1) > 0:
        f_mz = full150_ms1["mz"].values
        f_rt = full150_ms1["rt_min"].values
        f_h = full150_ms1["height"].values
        f_ord = np.argsort(f_mz)
        f_smz = f_mz[f_ord]
    else:
        f_mz = None

    # Pre-index Step 3 targeted MS2
    m2_mz = ms2_df["target_mz"].values
    m2_cid = ms2_df["contaminant_id"].values

    rows = []
    for _, pr in paper_sub.iterrows():
        cid = str(pr["Contaminant ID"]).strip()
        pmz = float(pr["m/z"])
        prt = float(pr["Average TR (min)"])
        adduct = str(pr["Ion adduct"]).strip()
        ident = str(pr["Structural Identity (if available)"]).replace("\n", " ").strip() if pd.notna(pr["Structural Identity (if available)"]) else ""

        pred_rt = float(rt_model.predict([prt])[0])

        # Window-gap check
        if pol == "Pos":
            in_win_gap = (pmz < 160.0) or (212.0 <= pmz < 219.0) or (pmz > 1440.0)
        else:
            in_win_gap = (pmz < 240.0) or (pmz > 1375.0)

        # Match in aligned windowed MS1 (+/- 15 ppm, +/- 0.75 min of predicted Exploris RT)
        tol = max(0.008, pmz * 15e-6)
        lo = np.searchsorted(a_smz, pmz - tol, side="left")
        hi = np.searchsorted(a_smz, pmz + tol, side="right")
        best_j = -1
        best_score = -1.0
        for k in range(lo, hi):
            j = a_ord[k]
            drt = abs(a_rt[j] - pred_rt)
            if drt <= 0.75:
                # Score favors higher height & closer RT
                sc = math.log10(max(a_h[j], 1.0)) - 2.0 * drt
                if sc > best_score:
                    best_score = sc
                    best_j = j

        ms1_src = ""
        obs_mz, obs_rt, obs_h, fid, in27, in30 = np.nan, np.nan, 0.0, None, False, False
        if best_j >= 0:
            ms1_src = "Windowed_Res120K"
            obs_mz = float(a_mz[best_j])
            obs_rt = float(a_rt[best_j])
            obs_h = float(a_h[best_j])
            fid = str(a_fid[best_j])
            in27 = bool(a_e27[best_j])
            in30 = bool(a_e30[best_j])
        elif f_mz is not None:
            # Check FullRange 150-1500 Res120K fallback (especially for 212-219 / >1440 gaps!)
            lo2 = np.searchsorted(f_smz, pmz - tol, side="left")
            hi2 = np.searchsorted(f_smz, pmz + tol, side="right")
            best_f = -1
            best_fs = -1.0
            for k in range(lo2, hi2):
                j = f_ord[k]
                drt = abs(f_rt[j] - pred_rt)
                if drt <= 0.75:
                    sc = math.log10(max(f_h[j], 1.0)) - 2.0 * drt
                    if sc > best_fs:
                        best_fs = sc
                        best_f = j
            if best_f >= 0:
                ms1_src = "Full150_Res120K_GapFill"
                obs_mz = float(f_mz[best_f])
                obs_rt = float(f_rt[best_f])
                obs_h = float(f_h[best_f])
                in27 = True

        # Match to Exploris Step 3 Targeted MS2 (by Contaminant ID + exact target m/z within 0.01 Da)
        m2_cand = np.where((m2_cid == cid) & (np.abs(m2_mz - pmz) <= 0.015))[0]
        if len(m2_cand) == 0:
            m2_cand = np.where(np.abs(m2_mz - pmz) <= 0.010)[0]
        if len(m2_cand) > 0:
            mr = ms2_df.iloc[m2_cand[0]]
            ms2_id = str(mr["ms2_id"])
            ms2_tier = str(mr["quality_tier"])
            ms2_sched_miss = bool(mr["sched_rt_missed_apex"])
            ms2_scheduled = True
        else:
            ms2_id = None
            ms2_tier = "D_NoMS2" if ms1_src else "NotDetected"
            ms2_sched_miss = False
            ms2_scheduled = False

        rows.append({
            "polarity": pol,
            "Contaminant_ID": cid,
            "paper_mz": pmz,
            "adduct": adduct,
            "paper_rt": prt,
            "identity": ident,
            "pred_exploris_rt": round(pred_rt, 4),
            "in_windowed_blind_gap": bool(in_win_gap),
            "ms1_detected": bool(ms1_src != ""),
            "ms1_source": ms1_src,
            "ms1_feature_id": fid,
            "obs_mz": round(obs_mz, 6) if not np.isnan(obs_mz) else np.nan,
            "err_ppm": round((obs_mz - pmz) / pmz * 1e6, 3) if not np.isnan(obs_mz) else np.nan,
            "obs_rt": round(obs_rt, 4) if not np.isnan(obs_rt) else np.nan,
            "rt_resid_obs_minus_pred": round(obs_rt - pred_rt, 4) if not np.isnan(obs_rt) else np.nan,
            "obs_height": round(obs_h, 1),
            "in_E27": in27,
            "in_E30": in30,
            "ms2_scheduled": ms2_scheduled,
            "ms2_id": ms2_id,
            "ms2_tier": ms2_tier,
            "ms2_sched_missed_apex": ms2_sched_miss,
        })
    return pd.DataFrame(rows)


def audit_ringing_ghosts_direct(pos_aligned, neg_aligned):
    """
    Direct raw Orbitrap Res120K MS1 + aligned-table audit of Bruker's 10 Pos Q-TOF ringing ghost rows
    (9 IDs: P0017, P0018, P0019, P0022, P0028x2, P0040, P0045, P0081, P0130) + bonus Neg P0164 (283.6304).
    """
    ghosts = [
        # (cid, ghost_mz, adduct, bruker_rt, parent_name, parent_mz, exp_parent_rt, raw_file, pol)
        ("P0017",  647.5962, "[M+H]+",   17.90, "Irgafos 168 [M+H]+",       647.45876, 17.612, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241115.raw",   "Pos"),
        ("P0019",  647.7034, "[M+H]+",   17.90, "Irgafos 168 [M+H]+",       647.45876, 17.612, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241115.raw",   "Pos"),
        ("P0081",  647.8163, "[M+H]+",   17.91, "Irgafos 168 [M+H]+",       647.45876, 17.612, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241115.raw",   "Pos"),
        ("P0022",  663.5934, "[M+H]+",   13.89, "Alcanox 240 [M+H]+",       663.45367, 13.279, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241115.raw",   "Pos"),
        ("P0028",  663.6978, "[M+H]+",   13.89, "Alcanox 240 [M+H]+",       663.45367, 13.279, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241115.raw",   "Pos"),
        ("P0018",  680.6222, "[M+H]+",   13.89, "Alcanox 240 [M+NH4]+",     680.48022, 13.279, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241115.raw",   "Pos"),
        ("P0028",  680.7293, "[M+NH4]+", 13.90, "Alcanox 240 [M+NH4]+",     680.48022, 13.279, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz500-760_Rep01_20241115.raw",   "Pos"),
        ("P0130",  764.7261, "[M+H]+",   13.88, "Alcanox 240 co-eluent",    764.56000, 13.279, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz750-1010_Rep01_20241115.raw",  "Pos"),
        ("P0040", 1343.1240, "[M+H]+",   13.89, "Alcanox 240 [2M+NH4]+",   1342.92662, 13.279, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz1025-1440_Rep01_20241115.raw", "Pos"),
        ("P0045", 1343.2720, "[M+H]+",   13.90, "Alcanox 240 [2M+NH4]+",   1342.92662, 13.279, "Pos_Eppendorf-E27-BX_MS1_Res120K_mz1025-1440_Rep01_20241115.raw", "Pos"),
        ("P0164",  283.6304, "[M-H]-",    7.59, "FA 18:0 [M-H]-",           283.26425,  6.082, "Neg_Eppendorf-E27-BX_MS1_Res120K_mz240-510_Rep01_20241112.raw",   "Neg"),
    ]

    # Cache scans per raw file for the narrow RT windows
    by_file = {}
    for g in ghosts:
        by_file.setdefault(g[7], []).append(g)

    rows = []
    for raw_fn, glist in by_file.items():
        raw = open_raw(os.path.join(RAW_DIR, raw_fn))
        try:
            hdr = raw.RunHeaderEx
            n1, n2 = int(hdr.FirstSpectrum), int(hdr.LastSpectrum)
            # Pre-read RT of scans
            rts = np.array([float(raw.RetentionTimeFromScanNumber(s)) for s in range(n1, n2 + 1)])
            for cid, gmz, add, brt, pname, pmz, prt, _, pol in glist:
                # Inspect raw MS1 scans within +/- 0.20 min of parent apex
                sidx = np.where(np.abs(rts - prt) <= 0.20)[0]
                p_max = 0.0
                g_max_15ppm = 0.0
                g_max_25ppm = 0.0
                g_hits = 0
                for si in sidx:
                    s = n1 + int(si)
                    mzs, ints = get_centroid_arrays(raw, s)
                    if len(mzs) == 0:
                        continue
                    # Parent intensity
                    ptol = pmz * 15e-6
                    plo = np.searchsorted(mzs, pmz - ptol)
                    phi = np.searchsorted(mzs, pmz + ptol)
                    if plo < phi:
                        p_max = max(p_max, float(np.max(ints[plo:phi])))
                    # Ghost intensity (+/-15 ppm & +/-25 ppm)
                    gtol15 = gmz * 15e-6
                    glo = np.searchsorted(mzs, gmz - gtol15)
                    ghi = np.searchsorted(mzs, gmz + gtol15)
                    if glo < ghi:
                        g_max_15ppm = max(g_max_15ppm, float(np.max(ints[glo:ghi])))
                        g_hits += 1
                    gtol25 = gmz * 25e-6
                    glo2 = np.searchsorted(mzs, gmz - gtol25)
                    ghi2 = np.searchsorted(mzs, gmz + gtol25)
                    if glo2 < ghi2:
                        g_max_25ppm = max(g_max_25ppm, float(np.max(ints[glo2:ghi2])))

                # Also check aligned MS1 feature table at parent RT (+/- 0.30 min, +/- 15 ppm)
                adf = pos_aligned if pol == "Pos" else neg_aligned
                sub = adf[(np.abs(adf["mz"] - gmz) / gmz * 1e6 <= 15.0) & (np.abs(adf["rt_min"] - prt) <= 0.30)]
                in_aligned = len(sub) > 0
                aligned_h = float(sub["max_height"].max()) if in_aligned else 0.0

                ratio_pct = (g_max_15ppm / p_max * 100.0) if p_max > 0 else np.nan
                # Unified transparent criterion: absent from aligned MS1 features at parent RT
                # AND raw Orbitrap MS1 centroid signal within +/-15 ppm is either at noise floor (<2e4)
                # or <0.05% of parent apex (<1/2000th of parent, ruling out Q-TOF saturation ghost)
                vanished = (not in_aligned) and ((g_max_15ppm < 2e4) or (not np.isnan(ratio_pct) and ratio_pct < 0.05))

                rows.append({
                    "polarity": pol,
                    "Contaminant_ID": cid,
                    "ghost_mz": gmz,
                    "adduct": add,
                    "bruker_rt": brt,
                    "parent_ion": pname,
                    "parent_mz": pmz,
                    "exploris_parent_rt": prt,
                    "n_raw_scans_checked": int(len(sidx)),
                    "parent_apex_raw_int": round(p_max, 1),
                    "ghost_max_raw_int_15ppm": round(g_max_15ppm, 1),
                    "ghost_max_raw_int_25ppm": round(g_max_25ppm, 1),
                    "ghost_scan_hits_15ppm": int(g_hits),
                    "ghost_to_parent_pct": round(ratio_pct, 6) if not np.isnan(ratio_pct) else np.nan,
                    "in_aligned_ms1_at_parent_rt": bool(in_aligned),
                    "aligned_ms1_height": round(aligned_h, 1),
                    "vanished_on_orbitrap": bool(vanished),
                })
        finally:
            raw.Dispose()
    return pd.DataFrame(rows)


def compare_ms2_libraries(exp_df, other_df, label, exp_rt_inv_model=None,
                          other_mz_col="precursor_mz", other_rt_col="apex_rt_min",
                          other_tier_col=None, other_status_col="status",
                          rt_tol_bruker=0.80, only_high_quality=True):
    """Compare Exploris sHCD30-40-50 vs another instrument's MS2 library (cosine & unweighted entropy)."""
    rows = []
    # Precompute arrays on other_df
    o_mzs = other_df[other_mz_col].values.astype(np.float64)
    o_rts = other_df[other_rt_col].values.astype(np.float64)

    for _, er in exp_df.iterrows():
        if only_high_quality and er["quality_tier"] != "A_High":
            continue
        if not only_high_quality and er["quality_tier"] not in ("A_High", "B1_Chimeric"):
            continue
        emz = float(er["precursor_mz"])
        # Use true MS1 RT if available for cross-LC RT matching; else apex_rt_min
        ert = float(er["ms1_global_rt_min"]) if pd.notna(er.get("ms1_global_rt_min")) else float(er["apex_rt_min"])
        if np.isnan(ert):
            continue
        pred_other_rt = float(exp_rt_inv_model.predict([ert])[0]) if exp_rt_inv_model is not None else ert

        dm_ppm = np.abs(o_mzs - emz) / emz * 1e6
        drt = np.abs(o_rts - pred_other_rt)
        cands = np.where((dm_ppm <= 15.0) & (drt <= rt_tol_bruker))[0]
        if len(cands) == 0:
            continue

        # Filter to valid/A_High candidates in other library
        valid_cands = []
        for ci in cands:
            orr = other_df.iloc[ci]
            if other_tier_col and other_tier_col in other_df.columns:
                if only_high_quality and orr[other_tier_col] != "A_High":
                    continue
                if orr[other_tier_col] in ("C_LowSignal", "D_NoMS2"):
                    continue
            elif other_status_col and other_status_col in other_df.columns:
                if orr[other_status_col] != "ok":
                    continue
                if only_high_quality and (bool(orr.get("chimeric_flag", False)) or bool(orr.get("low_frag_flag", False))):
                    continue
            valid_cands.append(ci)
        if not valid_cands:
            continue

        # Pick closest in RT (or best precursor purity/intensity)
        best_ci = min(valid_cands, key=lambda idx: drt[idx])
        orr = other_df.iloc[best_ci]

        e_wp = parse_peaks(er["consensus_ms2"], emz, remove_prec=False, min_mz=0.0)
        e_np = parse_peaks(er["consensus_ms2"], emz, remove_prec=True, min_mz=0.0)
        e_wp85 = parse_peaks(er["consensus_ms2"], emz, remove_prec=False, min_mz=85.0)
        e_np85 = parse_peaks(er["consensus_ms2"], emz, remove_prec=True, min_mz=85.0)

        omz = float(o_mzs[best_ci])
        o_wp = parse_peaks(orr["consensus_ms2"], omz, remove_prec=False, min_mz=0.0)
        o_np = parse_peaks(orr["consensus_ms2"], omz, remove_prec=True, min_mz=0.0)
        o_wp85 = parse_peaks(orr["consensus_ms2"], omz, remove_prec=False, min_mz=85.0)
        o_np85 = parse_peaks(orr["consensus_ms2"], omz, remove_prec=True, min_mz=85.0)

        if len(e_wp) == 0 or len(o_wp) == 0:
            continue

        e_tic_lt150 = float(np.sum(e_wp[e_wp[:, 0] < 150.0, 1]) / np.sum(e_wp[:, 1]))
        o_tic_lt150 = float(np.sum(o_wp[o_wp[:, 0] < 150.0, 1]) / np.sum(o_wp[:, 1]))

        rows.append({
            "comparison": label,
            "contaminant_id": er["contaminant_id"],
            "exploris_ms2_id": er["ms2_id"],
            "exploris_mz": emz,
            "exploris_rt": round(ert, 3),
            "exploris_sched_missed_apex": bool(er.get("sched_rt_missed_apex", False)),
            "other_mz": round(omz, 5),
            "other_rt": round(float(o_rts[best_ci]), 3),
            "cos_with_prec": round(cosine_sim(e_wp, o_wp), 4),
            "ent_with_prec": round(entropy_sim(e_wp, o_wp), 4),
            "cos_no_prec": round(cosine_sim(e_np, o_np), 4) if (len(e_np) and len(o_np)) else np.nan,
            "ent_no_prec": round(entropy_sim(e_np, o_np), 4) if (len(e_np) and len(o_np)) else np.nan,
            "cos_ge85_with_prec": round(cosine_sim(e_wp85, o_wp85), 4) if (len(e_wp85) and len(o_wp85)) else np.nan,
            "ent_ge85_with_prec": round(entropy_sim(e_wp85, o_wp85), 4) if (len(e_wp85) and len(o_wp85)) else np.nan,
            "cos_ge85_no_prec": round(cosine_sim(e_np85, o_np85), 4) if (len(e_np85) and len(o_np85)) else np.nan,
            "ent_ge85_no_prec": round(entropy_sim(e_np85, o_np85), 4) if (len(e_np85) and len(o_np85)) else np.nan,
            "exp_tic_frac_lt150": round(e_tic_lt150, 3),
            "other_tic_frac_lt150": round(o_tic_lt150, 3),
            "exp_min_frag": round(float(e_wp[:, 0].min()), 2),
            "other_min_frag": round(float(o_wp[:, 0].min()), 2),
        })
    return pd.DataFrame(rows)


def main():
    t0 = time.time()
    print("=== Step 4: Cross-LC RT Mapping, Ghost Audit & Cross-Instrument MS2 Comparison ===", flush=True)

    # Load Exploris Step 2 & Step 3 outputs
    pos_ms1 = pd.read_parquet(os.path.join(STEP2_DIR, "exploris_pos_aligned_ms1.parquet"))
    neg_ms1 = pd.read_parquet(os.path.join(STEP2_DIR, "exploris_neg_aligned_ms1.parquet"))
    pos_full150 = pd.read_parquet(os.path.join(STEP2_DIR, "stitched_Pos_E27_Full150_120K_1115.parquet"))

    pos_e27_ms2 = pd.read_parquet(os.path.join(STEP3_DIR, "exploris_pos_e27_targeted_shcd_library.parquet"))
    pos_e30_ms2 = pd.read_parquet(os.path.join(STEP3_DIR, "exploris_pos_e30_targeted_shcd_library.parquet"))
    pos_master_ms2 = pd.read_parquet(os.path.join(STEP3_DIR, "exploris_pos_master_targeted_shcd_library.parquet"))
    neg_e27_ms2 = pd.read_parquet(os.path.join(STEP3_DIR, "exploris_neg_e27_targeted_shcd_library.parquet"))

    # Load Paper 268 UBQ & Bruker baselines
    paper = pd.read_csv(PAPER_MS1_CSV)
    # Split Pos vs Neg strictly by trailing adduct polarity sign ('+' vs '-', handling 'ǂ' dagger!) -> exact 204 Pos + 64 Neg!
    is_pos_paper = paper["Ion adduct"].astype(str).str.contains(r"\+(?:ǂ)?$", regex=True)
    paper_pos = paper[is_pos_paper].reset_index(drop=True)
    paper_neg = paper[~is_pos_paper].reset_index(drop=True)
    print(f"Paper UBQ split: Pos={len(paper_pos)}, Neg={len(paper_neg)}, Total={len(paper)}", flush=True)

    bruker_ms1 = pd.read_parquet(BRUKER_MS1_PQ)
    bruker_tgt = pd.read_parquet(BRUKER_TGT_PQ)
    bruker_dda_pos = pd.read_parquet(BRUKER_DDA_POS_PQ)
    bruker_dda_neg = pd.read_parquet(BRUKER_DDA_NEG_PQ)
    bruker_dda_pos40 = bruker_dda_pos[bruker_dda_pos["ce"] == "CID40"].reset_index(drop=True)
    bruker_dda_pos20 = bruker_dda_pos[bruker_dda_pos["ce"] == "CID20"].reset_index(drop=True)
    bruker_dda_neg40 = bruker_dda_neg[bruker_dda_neg["ce"] == "CID40"].reset_index(drop=True)
    bruker_dda_neg20 = bruker_dda_neg[bruker_dda_neg["ce"] == "CID20"].reset_index(drop=True)

    # Load QE HF Stage B libraries (same Dionex BEH C18 LC as Bruker, dRT ~ 0.00 min) for rich MS2 anchor coverage
    qehf_pos40_p = os.path.join(QEHF_DIR, "stageB_full", "qehf_pos_shcd40_library.parquet")
    qehf_neg40_p = os.path.join(QEHF_DIR, "stageB_full", "qehf_neg_shcd40_library.parquet")
    pos_ref_list = [("Bruker_Tgt_CID40", bruker_tgt), ("Bruker_DDA_CID40", bruker_dda_pos40), ("Bruker_DDA_CID20", bruker_dda_pos20)]
    neg_ref_list = [("Bruker_DDA_CID40", bruker_dda_neg40), ("Bruker_DDA_CID20", bruker_dda_neg20)]
    if os.path.exists(qehf_pos40_p):
        pos_ref_list.append(("QEHF_StageB_sHCD40", pd.read_parquet(qehf_pos40_p)))
    if os.path.exists(qehf_neg40_p):
        neg_ref_list.append(("QEHF_StageB_sHCD40", pd.read_parquet(qehf_neg40_p)))

    # ------------------------------------------------------------------
    # 1. Cross-LC RT Mapping from MS2-Confirmed Ground-Truth Anchors!
    # ------------------------------------------------------------------
    pos_raw_anc, pos_clean_anc, pos_cl_df, pos_fwd_rt, pos_inv_rt, pos_rt_stats = build_ms2_anchors_and_rt_map(
        "Pos", pos_master_ms2, pos_ref_list, paper_pos, pos_ms1
    )
    neg_raw_anc, neg_clean_anc, neg_cl_df, neg_fwd_rt, neg_inv_rt, neg_rt_stats = build_ms2_anchors_and_rt_map(
        "Neg", neg_e27_ms2, neg_ref_list, paper_neg, neg_ms1
    )

    pos_clean_anc.to_csv(os.path.join(OUT_DIR, "rt_mapping_pos_ms2_anchors.csv"), index=False)
    pos_cl_df.to_csv(os.path.join(OUT_DIR, "rt_mapping_pos_elution_clusters.csv"), index=False)
    neg_clean_anc.to_csv(os.path.join(OUT_DIR, "rt_mapping_neg_ms2_anchors.csv"), index=False)
    neg_cl_df.to_csv(os.path.join(OUT_DIR, "rt_mapping_neg_elution_clusters.csv"), index=False)

    # Save dense lookup curve CSV (every 0.5 min of Bruker RT)
    grid_brt = np.arange(1.0, 22.5, 0.5)
    curve_df = pd.DataFrame({
        "bruker_rt_min": grid_brt,
        "pred_exploris_pos_rt_min": np.round(pos_fwd_rt.predict(grid_brt), 4),
        "pos_shift_exp_minus_brk": np.round(pos_fwd_rt.predict(grid_brt) - grid_brt, 4),
        "pred_exploris_neg_rt_min": np.round(neg_fwd_rt.predict(grid_brt), 4),
        "neg_shift_exp_minus_brk": np.round(neg_fwd_rt.predict(grid_brt) - grid_brt, 4),
    })
    curve_df.to_csv(os.path.join(OUT_DIR, "cross_lc_rt_mapping_curve.csv"), index=False)

    print("\n=== CROSS-LC RT MAPPING (LOOCV on MS2-Confirmed Anchors) ===")
    print("POS:", json.dumps(pos_rt_stats, indent=2))
    print("NEG:", json.dumps(neg_rt_stats, indent=2))

    # Cross-check against Carlos's manual Excel curation (read-only cross-check!)
    carlos_summary = {}
    if os.path.exists(CARLOS_XLSX):
        cdf = pd.read_excel(CARLOS_XLSX)
        cdf["carlos_rt_num"] = pd.to_numeric(cdf["RT MS-DIAL Carlos"], errors="coerce")
        cdf["carlos_mz_num"] = pd.to_numeric(cdf["mz MS-DIAL Carlos"], errors="coerce")
        valid_c = cdf[cdf["carlos_rt_num"].notna() & cdf["QTOF RT"].notna()].copy()
        valid_c["pred_nov15_rt"] = pos_fwd_rt.predict(valid_c["QTOF RT"].values)
        valid_c["carlos_minus_nov15_pred"] = valid_c["carlos_rt_num"] - valid_c["pred_nov15_rt"]
        valid_c.to_csv(os.path.join(OUT_DIR, "carlos_manual_curation_crosscheck.csv"), index=False)
        carlos_summary = {
            "total_rows": int(len(cdf)),
            "n_nop_or_missing": int(cdf["carlos_rt_num"].isna().sum()),
            "n_numeric_curated": int(len(valid_c)),
            "median_carlos_minus_nov15_pred_min": round(float(valid_c["carlos_minus_nov15_pred"].median()), 4),
            "mae_carlos_vs_nov15_pred_min": round(float(np.abs(valid_c["carlos_minus_nov15_pred"]).mean()), 4),
            "n_within_0p3min": int((np.abs(valid_c["carlos_minus_nov15_pred"]) <= 0.30).sum()),
            "n_disagree_gt1min": int((np.abs(valid_c["carlos_minus_nov15_pred"]) > 1.0).sum()),
        }
        print("\nCarlos Manual Curation Cross-Check:", json.dumps(carlos_summary))

    # ------------------------------------------------------------------
    # 2. Paper 268 UBQ Recall + Bruker Ubiquitous Pos Recall on Exploris
    # ------------------------------------------------------------------
    ghost_ids = {"P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130"}
    pos_ubq = match_paper_ubq(paper_pos, "Pos", pos_fwd_rt, pos_ms1, pos_full150, pos_master_ms2)
    pos_ubq["is_bruker_ringing_ghost"] = pos_ubq["Contaminant_ID"].isin(ghost_ids)
    neg_ubq = match_paper_ubq(paper_neg, "Neg", neg_fwd_rt, neg_ms1, None, neg_e27_ms2)
    neg_ubq["is_bruker_ringing_ghost"] = neg_ubq["Contaminant_ID"] == "P0164"

    pos_ubq.to_csv(os.path.join(OUT_DIR, "paper_204pos_ubq_exploris_recall.csv"), index=False)
    neg_ubq.to_csv(os.path.join(OUT_DIR, "paper_64neg_ubq_exploris_recall.csv"), index=False)

    pos_ng = pos_ubq[~pos_ubq["is_bruker_ringing_ghost"]]
    pos_det_all = int(pos_ubq["ms1_detected"].sum())
    pos_det_ng = int(pos_ng["ms1_detected"].sum())
    pos_det_ng_win = int((pos_ng["ms1_source"] == "Windowed_Res120K").sum())
    pos_det_ng_gap = int((pos_ng["ms1_source"] == "Full150_Res120K_GapFill").sum())
    neg_det = int(neg_ubq["ms1_detected"].sum())

    # Bruker 1,857 ubiquitous Pos recall on Exploris (features present in E27 & E30 & FC >= 3 vs Blank)
    # Check exact columns in bruker_ms1
    ubq_mask = (bruker_ms1["FC_E27n30_vs_Blk"] >= 3.0) if "FC_E27n30_vs_Blk" in bruker_ms1.columns else (bruker_ms1["n_files"] >= 10)
    if "is_ubq_pos" in bruker_ms1.columns:
        ubq_mask = bruker_ms1["is_ubq_pos"].astype(bool)
    elif all(c in bruker_ms1.columns for c in ["E27_4uL_20241123_n", "E30_4uL_20241123_n", "FC_E27_4uL_vs_Blk", "FC_E30_4uL_vs_Blk"]):
        ubq_mask = (
            (bruker_ms1["E27_4uL_20241123_n"] >= 3)
            & (bruker_ms1["E30_4uL_20241123_n"] >= 3)
            & (bruker_ms1["FC_E27_4uL_vs_Blk"] >= 3.0)
            & (bruker_ms1["FC_E30_4uL_vs_Blk"] >= 3.0)
        )
    brk_ubq = bruker_ms1[ubq_mask].reset_index(drop=True)
    # Match brk_ubq -> Exploris Pos aligned MS1 via LOWESS RT curve
    emz = pos_ms1["mz"].values
    ert = pos_ms1["rt_min"].values
    eord = np.argsort(emz)
    esmz = emz[eord]
    pred_brt = pos_fwd_rt.predict(brk_ubq["rt_min"].values)
    brk_hits = 0
    brk_ppms = []
    brk_drts = []
    for i, br in brk_ubq.iterrows():
        m = float(br["mz"])
        pr = float(pred_brt[i])
        tol = max(0.008, m * 15e-6)
        lo = np.searchsorted(esmz, m - tol, side="left")
        hi = np.searchsorted(esmz, m + tol, side="right")
        best_j = -1
        best_drt = 1e9
        for k in range(lo, hi):
            j = eord[k]
            d = abs(ert[j] - pr)
            if d <= 0.75 and d < best_drt:
                best_drt = d
                best_j = j
        if best_j >= 0:
            brk_hits += 1
            brk_ppms.append((emz[best_j] - m) / m * 1e6)
            brk_drts.append(ert[best_j] - pr)

    print(f"\n=== MS1 RECALL ON EXPLORIS 240 ===")
    print(f"Paper Pos UBQ (all 204): {pos_det_all}/204 ({pos_det_all/204*100:.1f}%)")
    print(f"Paper Pos UBQ (194 non-ghost): {pos_det_ng}/194 ({pos_det_ng/194*100:.1f}%) "
          f"[Windowed={pos_det_ng_win}, Full150_GapFill={pos_det_ng_gap}, med_ppm={pos_ng['err_ppm'].median():.2f}, med_abs_rt_resid={pos_ng['rt_resid_obs_minus_pred'].abs().median():.3f} min]")
    print(f"Paper Neg UBQ (64): {neg_det}/64 ({neg_det/64*100:.1f}%) "
          f"[med_ppm={neg_ubq['err_ppm'].median():.2f}, med_abs_rt_resid={neg_ubq['rt_resid_obs_minus_pred'].abs().median():.3f} min]")
    print(f"Bruker Ubiquitous Pos ({len(brk_ubq)}): {brk_hits}/{len(brk_ubq)} ({brk_hits/max(len(brk_ubq),1)*100:.1f}%) "
          f"[med_ppm={np.median(brk_ppms):.2f}, med_abs_rt_resid={np.median(np.abs(brk_drts)):.3f} min]")

    # ------------------------------------------------------------------
    # 3. Direct Raw MS1 Audit of Bruker's 10 Pos Q-TOF Ringing Ghosts (+ Neg P0164)
    # ------------------------------------------------------------------
    ghost_df = audit_ringing_ghosts_direct(pos_ms1, neg_ms1)
    ghost_df.to_csv(os.path.join(OUT_DIR, "bruker_ringing_ghosts_exploris_audit.csv"), index=False)
    pos_ghosts = ghost_df[ghost_df["polarity"] == "Pos"]
    neg_ghost_p164 = ghost_df[ghost_df["polarity"] == "Neg"]
    print(f"\n=== BRUKER Q-TOF RINGING GHOST AUDIT ON EXPLORIS 240 ===")
    print(f"Pos 10 ghosts vanished: {int(pos_ghosts['vanished_on_orbitrap'].sum())}/{len(pos_ghosts)}")
    print(f"Neg P0164 vanished: {int(neg_ghost_p164['vanished_on_orbitrap'].sum())}/{len(neg_ghost_p164)}")
    print(ghost_df[["polarity", "Contaminant_ID", "ghost_mz", "parent_apex_raw_int", "ghost_max_raw_int_15ppm", "ghost_to_parent_pct", "in_aligned_ms1_at_parent_rt", "vanished_on_orbitrap"]].to_string(index=False))

    # ------------------------------------------------------------------
    # 4. Cross-Instrument MS2 Comparison (Bruker CID40/20 + QE HF sHCD20/40 + Exploris E27 vs E30)
    # ------------------------------------------------------------------
    comp_dfs = []
    # Exploris Pos E27 vs E30 internal reproducibility (same LC, no RT shift!)
    comp_dfs.append(compare_ms2_libraries(
        pos_e27_ms2, pos_e30_ms2, "Exploris_Pos_E27_vs_E30_AHigh",
        exp_rt_inv_model=None, other_mz_col="precursor_mz", other_rt_col="apex_rt_min",
        other_tier_col="quality_tier", rt_tol_bruker=0.30, only_high_quality=True
    ))
    # Exploris Pos Master vs Bruker Targeted CID40
    comp_dfs.append(compare_ms2_libraries(
        pos_master_ms2, bruker_tgt, "Exploris_Pos_sHCD304050_vs_Bruker_Tgt_CID40",
        exp_rt_inv_model=pos_inv_rt, other_mz_col="target_mz", other_rt_col="apex_rt_min",
        other_tier_col=None, other_status_col="status", rt_tol_bruker=0.90, only_high_quality=True
    ))
    # Exploris Pos Master vs Bruker DDA CID40 & CID20
    comp_dfs.append(compare_ms2_libraries(
        pos_master_ms2, bruker_dda_pos40, "Exploris_Pos_sHCD304050_vs_Bruker_DDA_CID40",
        exp_rt_inv_model=pos_inv_rt, other_mz_col="precursor_mz", other_rt_col="apex_rt_min",
        other_tier_col=None, other_status_col="status", rt_tol_bruker=0.90, only_high_quality=True
    ))
    comp_dfs.append(compare_ms2_libraries(
        pos_master_ms2, bruker_dda_pos20, "Exploris_Pos_sHCD304050_vs_Bruker_DDA_CID20",
        exp_rt_inv_model=pos_inv_rt, other_mz_col="precursor_mz", other_rt_col="apex_rt_min",
        other_tier_col=None, other_status_col="status", rt_tol_bruker=0.90, only_high_quality=True
    ))
    # Exploris Neg E27 vs Bruker DDA Neg CID40 & CID20
    comp_dfs.append(compare_ms2_libraries(
        neg_e27_ms2, bruker_dda_neg40, "Exploris_Neg_sHCD304050_vs_Bruker_DDA_CID40",
        exp_rt_inv_model=neg_inv_rt, other_mz_col="precursor_mz", other_rt_col="apex_rt_min",
        other_tier_col=None, other_status_col="status", rt_tol_bruker=0.90, only_high_quality=True
    ))
    comp_dfs.append(compare_ms2_libraries(
        neg_e27_ms2, bruker_dda_neg20, "Exploris_Neg_sHCD304050_vs_Bruker_DDA_CID20",
        exp_rt_inv_model=neg_inv_rt, other_mz_col="precursor_mz", other_rt_col="apex_rt_min",
        other_tier_col=None, other_status_col="status", rt_tol_bruker=0.90, only_high_quality=True
    ))

    # Exploris vs Thermo QE HF (read-only! Prefer Stage B if available, else Stage A pilot!)
    qehf_candidates = [
        ("Pos_sHCD40", pos_master_ms2, pos_inv_rt, [
            os.path.join(QEHF_DIR, "stageB_full", "qehf_pos_shcd40_library.parquet"),
            os.path.join(QEHF_DIR, "stageA_pilot", "e27_pos_shcd40_ms2.parquet"),
        ]),
        ("Pos_sHCD20", pos_master_ms2, pos_inv_rt, [
            os.path.join(QEHF_DIR, "stageB_full", "qehf_pos_shcd20_library.parquet"),
            os.path.join(QEHF_DIR, "stageA_pilot", "e27_pos_shcd20_ms2.parquet"),
        ]),
        ("Neg_sHCD40", neg_e27_ms2, neg_inv_rt, [
            os.path.join(QEHF_DIR, "stageB_full", "qehf_neg_shcd40_library.parquet"),
            os.path.join(QEHF_DIR, "stageA_pilot", "e27_neg_shcd40_ms2.parquet"),
        ]),
        ("Neg_sHCD20", neg_e27_ms2, neg_inv_rt, [
            os.path.join(QEHF_DIR, "stageB_full", "qehf_neg_shcd20_library.parquet"),
            os.path.join(QEHF_DIR, "stageA_pilot", "e27_neg_shcd20_ms2.parquet"),
        ]),
    ]
    qehf_sources_used = {}
    for qtag, edf, inv_m, paths in qehf_candidates:
        qp = next((p for p in paths if os.path.exists(p)), None)
        if qp is not None:
            qehf_sources_used[qtag] = qp
            qdf = pd.read_parquet(qp)
            comp_dfs.append(compare_ms2_libraries(
                edf, qdf, f"Exploris_sHCD304050_vs_QEHF_{qtag}",
                exp_rt_inv_model=inv_m, other_mz_col="precursor_mz", other_rt_col="apex_rt_min",
                other_tier_col="quality_tier", rt_tol_bruker=1.00, only_high_quality=True
            ))

    # Also vs Agilent 6546 Targeted CID40 (read-only bonus cross-check!)
    ag_pos_p = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2/agilent_pos_targeted_cid40_library.parquet")
    ag_neg_p = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step3_targeted_ms2/agilent_neg_targeted_cid40_library.parquet")
    if os.path.exists(ag_pos_p):
        agp = pd.read_parquet(ag_pos_p)
        mcol = "ms1_mz" if "ms1_mz" in agp.columns else ("obs_prec_mz" if "obs_prec_mz" in agp.columns else "target_mz")
        rcol = "bruker_rt_min" if "bruker_rt_min" in agp.columns else ("sched_rt_min" if "sched_rt_min" in agp.columns else "apex_rt_min")
        comp_dfs.append(compare_ms2_libraries(
            pos_master_ms2, agp, "Exploris_Pos_sHCD304050_vs_Agilent_Tgt_CID40",
            exp_rt_inv_model=pos_inv_rt, other_mz_col=mcol, other_rt_col=rcol,
            other_tier_col="quality_tier", rt_tol_bruker=1.20, only_high_quality=True
        ))
    if os.path.exists(ag_neg_p):
        agn = pd.read_parquet(ag_neg_p)
        mcol = "ms1_mz" if "ms1_mz" in agn.columns else ("obs_prec_mz" if "obs_prec_mz" in agn.columns else "target_mz")
        rcol = "bruker_rt_min" if "bruker_rt_min" in agn.columns else ("sched_rt_min" if "sched_rt_min" in agn.columns else "apex_rt_min")
        comp_dfs.append(compare_ms2_libraries(
            neg_e27_ms2, agn, "Exploris_Neg_sHCD304050_vs_Agilent_Tgt_CID40",
            exp_rt_inv_model=neg_inv_rt, other_mz_col=mcol, other_rt_col=rcol,
            other_tier_col="quality_tier", rt_tol_bruker=1.20, only_high_quality=True
        ))

    all_comp = pd.concat([d for d in comp_dfs if len(d) > 0], ignore_index=True)
    all_comp.to_csv(os.path.join(OUT_DIR, "cross_instrument_ms2_pairwise.csv"), index=False)

    sum_rows = []
    for cname, grp in all_comp.groupby("comparison", sort=False):
        sum_rows.append({
            "comparison": cname,
            "n_pairs": int(len(grp)),
            "med_cos_with_prec": round(float(grp["cos_with_prec"].median()), 4),
            "med_ent_with_prec": round(float(grp["ent_with_prec"].median()), 4),
            "med_cos_no_prec": round(float(grp["cos_no_prec"].dropna().median()), 4) if grp["cos_no_prec"].notna().any() else np.nan,
            "med_ent_no_prec": round(float(grp["ent_no_prec"].dropna().median()), 4) if grp["ent_no_prec"].notna().any() else np.nan,
            "med_cos_ge85_wp": round(float(grp["cos_ge85_with_prec"].dropna().median()), 4) if grp["cos_ge85_with_prec"].notna().any() else np.nan,
            "med_ent_ge85_wp": round(float(grp["ent_ge85_with_prec"].dropna().median()), 4) if grp["ent_ge85_with_prec"].notna().any() else np.nan,
            "med_cos_ge85_np": round(float(grp["cos_ge85_no_prec"].dropna().median()), 4) if grp["cos_ge85_no_prec"].notna().any() else np.nan,
            "med_ent_ge85_np": round(float(grp["ent_ge85_no_prec"].dropna().median()), 4) if grp["ent_ge85_no_prec"].notna().any() else np.nan,
            "med_exp_tic_lt150": round(float(grp["exp_tic_frac_lt150"].median()), 3),
            "med_other_tic_lt150": round(float(grp["other_tic_frac_lt150"].median()), 3),
        })
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(os.path.join(OUT_DIR, "cross_instrument_ms2_summary.csv"), index=False)

    print("\n=== CROSS-INSTRUMENT MS2 SIMILARITY SUMMARY (A_High pairs) ===")
    print(sum_df.to_string(index=False))

    # Save unified Step 4 JSON summary
    step4_json = {
        "runtime_sec": round(time.time() - t0, 1),
        "pos_rt_mapping": pos_rt_stats,
        "neg_rt_mapping": neg_rt_stats,
        "carlos_curation_crosscheck": carlos_summary,
        "paper_ubq_recall": {
            "pos_all_204_detected": pos_det_all,
            "pos_non_ghost_194_detected": pos_det_ng,
            "pos_non_ghost_windowed_120k": pos_det_ng_win,
            "pos_non_ghost_full150_gapfill": pos_det_ng_gap,
            "pos_non_ghost_med_ppm": round(float(pos_ng["err_ppm"].median()), 3),
            "pos_non_ghost_med_abs_rt_resid": round(float(pos_ng["rt_resid_obs_minus_pred"].abs().median()), 4),
            "neg_64_detected": neg_det,
            "neg_64_med_ppm": round(float(neg_ubq["err_ppm"].median()), 3),
            "neg_64_med_abs_rt_resid": round(float(neg_ubq["rt_resid_obs_minus_pred"].abs().median()), 4),
        },
        "bruker_ubq_pos_recall": {
            "n_bruker_ubq": int(len(brk_ubq)),
            "n_detected_exploris": int(brk_hits),
            "pct_detected": round(brk_hits / max(len(brk_ubq), 1) * 100.0, 2),
            "med_ppm": round(float(np.median(brk_ppms)), 3) if brk_ppms else np.nan,
            "med_abs_rt_resid_min": round(float(np.median(np.abs(brk_drts))), 4) if brk_drts else np.nan,
        },
        "ringing_ghosts_audit": {
            "pos_10_vanished_count": int(pos_ghosts["vanished_on_orbitrap"].sum()),
            "pos_10_total": int(len(pos_ghosts)),
            "neg_P0164_vanished": bool(neg_ghost_p164["vanished_on_orbitrap"].iloc[0]) if len(neg_ghost_p164) else None,
        },
        "qehf_sources_used": qehf_sources_used,
        "ms2_comparison_summary": sum_rows,
    }
    with open(os.path.join(OUT_DIR, "step4_summary.json"), "w") as f:
        json.dump(step4_json, f, indent=2)
    print(f"\nStep 4 finished in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
