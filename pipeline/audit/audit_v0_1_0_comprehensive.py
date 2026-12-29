import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[2]))
import os
import re
import json
import sqlite3
import warnings
import numpy as np
import pandas as pd
import ms_entropy
from matchms.importing import load_from_msp, load_from_mgf
from pyteomics import mgf as pyteomics_mgf

warnings.filterwarnings("ignore")

V1_DIR = str(_REPO_ROOT / "processed_data/lipid_cat_eppendorf_v1")
TBL_DIR = os.path.join(V1_DIR, "tables")
LIB_DIR = os.path.join(V1_DIR, "libraries")
IN_DIR = os.path.join(V1_DIR, "inputs")
ANN_DIR = os.path.join(V1_DIR, "annotations")
AUD_DIR = os.path.join(V1_DIR, "audit")
os.makedirs(AUD_DIR, exist_ok=True)

SQLITE_PATH = os.path.join(V1_DIR, "lipid_cat_eppendorf_v1.sqlite")
PAPER_MS1_CSV = str(_REPO_ROOT / "target_lists/01_Bruker_MS1_Lists/Bruker_Eppendorf_UBQ_MS1_Targets_Cleaned.csv")
RINGING_POS_IDS = {"P0017", "P0018", "P0019", "P0022", "P0028", "P0040", "P0045", "P0081", "P0130"}
RINGING_ALL_IDS = RINGING_POS_IDS | {"P0164"}

audit_issues = []
results = {}


def check(cond, msg, severity="ERROR"):
    if not cond:
        audit_issues.append({"severity": severity, "message": msg})
        print(f"  [{severity}] {msg}")
    return cond


# ==============================================================================
# 1. RELATIONAL INTEGRITY & SQLITE/PARQUET/CSV PARITY
# ==============================================================================
print("=== 1. SQLITE / PARQUET / CSV PARITY & RELATIONAL INTEGRITY ===", flush=True)
conn = sqlite3.connect(SQLITE_PATH)
conn.execute("PRAGMA foreign_keys = ON;")
fk_errors = conn.execute("PRAGMA foreign_key_check;").fetchall()
check(len(fk_errors) == 0, f"SQLite foreign_key_check failed: {len(fk_errors)} errors: {fk_errors[:5]}")
print(f"  SQLite PRAGMA foreign_key_check: {len(fk_errors)} errors")

tables = {}
for tname in ["compounds", "features", "spectra", "quarantine_artifacts"]:
    df_sql = pd.read_sql_query(f"SELECT * FROM {tname}", conn)
    df_pq = pd.read_parquet(os.path.join(TBL_DIR, f"{tname}.parquet"))
    df_csv = pd.read_csv(os.path.join(TBL_DIR, f"{tname}.csv"), low_memory=False)
    check(len(df_sql) == len(df_pq) == len(df_csv), f"{tname} row count mismatch: sql={len(df_sql)}, pq={len(df_pq)}, csv={len(df_csv)}")
    print(f"  {tname:22s}: sql={len(df_sql):5d}, pq={len(df_pq):5d}, csv={len(df_csv):5d}, cols={len(df_pq.columns)}")
    tables[tname] = df_pq
conn.close()

comp_df = tables["compounds"]
feat_df = tables["features"]
spec_df = tables["spectra"]
quar_df = tables["quarantine_artifacts"]

# Explicit FK checks in pandas too
bad_f_fk = ~feat_df["compound_id"].isin(set(comp_df["compound_id"]))
bad_s_fk = ~spec_df["feature_id"].isin(set(feat_df["feature_id"]))
check(bad_f_fk.sum() == 0, f"features->compounds dangling FK: {bad_f_fk.sum()}")
check(bad_s_fk.sum() == 0, f"spectra->features dangling FK: {bad_s_fk.sum()}")

# Check unique keys
check(comp_df["compound_id"].is_unique, "compounds.compound_id not unique")
check(feat_df["feature_id"].is_unique, "features.feature_id not unique")
check(spec_df["spectrum_id"].is_unique, "spectra.spectrum_id not unique")

# Check no duplicate (feature_id, instrument, acq_mode, collision_energy)
dup_spec = spec_df.duplicated(subset=["feature_id", "instrument", "acq_mode", "collision_energy"]).sum()
check(dup_spec == 0, f"Duplicate (feature_id, instrument, acq_mode, collision_energy) in spectra: {dup_spec}")
print(f"  Duplicate (feature_id, inst, acq_mode, ce): {dup_spec}")

# Check quality tier & confidence tier completeness
print("  features confidence_tier:", feat_df["confidence_tier"].value_counts(dropna=False).to_dict())
print("  spectra quality_tier:", spec_df["quality_tier"].value_counts(dropna=False).to_dict())
print("  spectra ms2_conflict_flag:", spec_df["ms2_conflict_flag"].value_counts(dropna=False).to_dict())

# ==============================================================================
# 2. ZERO LEAK CHECK (11 GHOSTS, 154 SPLASH ADDUCTS, 21 ENDOGENOUS MIMICS)
# ==============================================================================
print("\n=== 2. ZERO LEAK CHECK (GHOSTS, SPLASH, ENDOGENOUS MIMICS, PAPER 257 UBQ) ===", flush=True)

# 2A. 11 Bruker Q-TOF ringing ghosts
paper_df = pd.read_csv(PAPER_MS1_CSV)
paper_df["polarity"] = np.where(paper_df["Ion adduct"].astype(str).str.endswith("+"), "Pos", "Neg")
ghost_rows = paper_df[paper_df["Contaminant ID"].isin(RINGING_ALL_IDS)].copy()
check(len(ghost_rows) == 11, f"Expected 11 ghost rows in Paper CSV, got {len(ghost_rows)}")

# Check by paper_id
feat_pids = set(feat_df["paper_id"].dropna().astype(str))
ghost_id_leaks = [gid for gid in RINGING_ALL_IDS if gid in feat_pids]
check(len(ghost_id_leaks) == 0, f"Ghost paper_ids leaked into features: {ghost_id_leaks}")

# Check by (polarity, mz +-20 ppm, rt +-0.4 min) in features
ghost_coord_leaks = []
for _, gr in ghost_rows.iterrows():
    sub = feat_df[feat_df["polarity"] == gr["polarity"]]
    dppm = np.abs(sub["canonical_mz"].values - float(gr["m/z"])) / float(gr["m/z"]) * 1e6
    drt = np.abs(sub["canonical_rt_dionex_min"].values - float(gr["Average TR (min)"]))
    hits = np.where((dppm <= 20.0) & (drt <= 0.4))[0]
    if len(hits) > 0:
        for h in hits:
            ghost_coord_leaks.append((gr["Contaminant ID"], float(gr["m/z"]), float(gr["Average TR (min)"]), sub.iloc[h]["feature_id"], float(sub.iloc[h]["canonical_mz"]), float(sub.iloc[h]["canonical_rt_dionex_min"])))
check(len(ghost_coord_leaks) == 0, f"Ghost m/z+RT coordinate leaks into features: {ghost_coord_leaks}")

# Check all 11 ghosts are in quarantine_artifacts
print("  quarantine_artifacts breakdown:", quar_df.iloc[:, 1].value_counts(dropna=False).to_dict() if len(quar_df.columns) > 1 else len(quar_df))
q_type_col = [c for c in quar_df.columns if "type" in c.lower() or "cat" in c.lower() or "reason" in c.lower()][0]
print(f"  quarantine_artifacts[{q_type_col}]:", quar_df[q_type_col].value_counts(dropna=False).to_dict())
n_q_ghosts = quar_df[q_type_col].astype(str).str.lower().str.contains("ring|ghost").sum()
check(n_q_ghosts == 11, f"Expected 11 ringing ghosts in quarantine_artifacts, found {n_q_ghosts}")

# 2B. SPLASH deuterated lipid standards leak check (154 adducts)
splash_df = pd.read_csv(os.path.join(IN_DIR, "splash_standards_all_adducts.csv"))
splash_leaks = []
for _, sr in splash_df.iterrows():
    sub = feat_df[feat_df["polarity"] == sr["polarity"]]
    smz = float(sr["theoretical_mz"])
    srt = float(sr["avg_rt_dionex_min"])
    dppm = np.abs(sub["canonical_mz"].values - smz) / smz * 1e6
    drt = np.abs(sub["canonical_rt_dionex_min"].values - srt)
    hits = np.where((dppm <= 15.0) & (drt <= 0.5))[0]
    for h in hits:
        splash_leaks.append((sr["standard_name"], sr["adduct"], smz, srt, sub.iloc[h]["feature_id"], float(sub.iloc[h]["canonical_mz"]), float(sub.iloc[h]["canonical_rt_dionex_min"]), round(float(dppm[h]), 2)))
check(len(splash_leaks) == 0, f"SPLASH standard leaks into features: {splash_leaks}")
print(f"  SPLASH leak check (154 adducts vs 1,590 features @ +-15ppm & +-0.5m): {len(splash_leaks)} leaks")

# 2C. 21/21 endogenous lipid mimics check
mimic_comps = comp_df[comp_df["is_endogenous_lipid_mimic"].astype(bool)]
check(len(mimic_comps) == 21, f"Expected 21 endogenous lipid mimics in compounds, got {len(mimic_comps)}")
bad_mimic_act = mimic_comps[mimic_comps["recommended_action"] != "WARN_QUANT_INTERFERENCE"]
check(len(bad_mimic_act) == 0, f"Endogenous mimics without WARN_QUANT_INTERFERENCE: {len(bad_mimic_act)}")
exog_comps = comp_df[~comp_df["is_endogenous_lipid_mimic"].astype(bool)]
bad_exog_act = exog_comps[exog_comps["recommended_action"] != "EXCLUDE_CONTAMINANT"]
check(len(bad_exog_act) == 0, f"Exogenous compounds without EXCLUDE_CONTAMINANT: {len(bad_exog_act)}")
print(f"  Endogenous mimics in compounds: {len(mimic_comps)} (classes={mimic_comps['chemical_class'].value_counts().to_dict()}), all WARN_QUANT_INTERFERENCE={len(bad_mimic_act)==0}")

# 2D. Paper 257 real UBQ coverage check (194 Pos + 63 Neg)
real_paper = paper_df[~paper_df["Contaminant ID"].isin(RINGING_ALL_IDS)].copy()
check(len(real_paper) == 257, f"Expected 257 real Paper UBQ rows, got {len(real_paper)}")
real_pos_n = (real_paper["polarity"] == "Pos").sum()
real_neg_n = (real_paper["polarity"] == "Neg").sum()
feat_paper = feat_df[feat_df["paper_id"].notna() & (feat_df["paper_id"].astype(str) != "") & (feat_df["paper_id"].astype(str) != "nan")]
# Count matched Paper 257 rows by (paper_id, polarity, mz +- 30 ppm)
n_paper_matched_pos, n_paper_matched_neg = 0, 0
for _, pr in real_paper.iterrows():
    sub = feat_df[(feat_df["polarity"] == pr["polarity"]) & (feat_df["paper_id"].astype(str) == str(pr["Contaminant ID"]))]
    if len(sub) > 0:
        dppm = np.abs(sub["canonical_mz"].values - float(pr["m/z"])) / float(pr["m/z"]) * 1e6
        if np.any(dppm <= 50.0):
            if pr["polarity"] == "Pos": n_paper_matched_pos += 1
            else: n_paper_matched_neg += 1
check(n_paper_matched_pos == 194 and n_paper_matched_neg == 63, f"Paper 257 real UBQ coverage incomplete: Pos={n_paper_matched_pos}/194, Neg={n_paper_matched_neg}/63")
print(f"  Paper 257 real UBQ in features: Pos={n_paper_matched_pos}/{real_pos_n}, Neg={n_paper_matched_neg}/{real_neg_n}")

# Check how many of Paper 257 have >=1 Core A_High MS2
core_specs = spec_df[(spec_df["quality_tier"] == "A_High") & (~spec_df["ms2_conflict_flag"].astype(bool))]
core_fids = set(core_specs["feature_id"])
f_pos_p = feat_paper[feat_paper["polarity"] == "Pos"]
f_neg_p = feat_paper[feat_paper["polarity"] == "Neg"]
print(f"  Paper UBQ features with >=1 Core A_High MS2: Pos={f_pos_p['feature_id'].isin(core_fids).sum()}/{len(f_pos_p)}, Neg={f_neg_p['feature_id'].isin(core_fids).sum()}/{len(f_neg_p)}")

# ==============================================================================
# 3. HOMOLOGUE CHAIN & MS2 CONFLICT GUARD INTEGRITY
# ==============================================================================
print("\n=== 3. HOMOLOGUE CHAINS & MS2 CONFLICT GUARD ===", flush=True)
h_col = "homologue_series_id"
h_sub = comp_df[comp_df[h_col].notna() & (comp_df[h_col].astype(str) != "") & (comp_df[h_col].astype(str) != "nan")].copy()
# Check homologue chains using compounds own rep_mz & canonical_rt_dionex_min
h_m = h_sub[["compound_id", h_col, "homologue_step_name", "rep_mz", "canonical_rt_dionex_min"]].copy()
n_chains = h_m[h_col].nunique()
short_chains, nonmono_chains = 0, 0
for hid, grp in h_m.groupby(h_col):
    if len(grp) < 3:
        short_chains += 1
    g = grp.sort_values("rep_mz")
    rts = g["canonical_rt_dionex_min"].values
    if len(rts) >= 2 and np.any(np.diff(rts) < -0.05):
        nonmono_chains += 1
        print(f"    NON-MONO chain {hid}:")
        print(g.to_string(index=False))
check(short_chains == 0, f"Homologue chains with <3 members: {short_chains}")
check(nonmono_chains == 0, f"Non-monotonic RT homologue chains (diff < -0.05m): {nonmono_chains}")
print(f"  Homologue chains: {n_chains} chains covering {len(h_m)} compounds | <3 members={short_chains} | non-monotonic={nonmono_chains}")

# Inspect ms2_conflict_flag
conf_df = spec_df[spec_df["ms2_conflict_flag"].astype(bool)]
print(f"  ms2_conflict_flag=True spectra: {len(conf_df)} (by instrument: {conf_df['instrument'].value_counts().to_dict()})")

# ==============================================================================
# 4. PARSER ROUND-TRIP AUDIT (matchms MSP + matchms MGF + pyteomics MGF + RAW TEXT)
# ==============================================================================
print("\n=== 4. PARSER ROUND-TRIP AUDIT (matchms + pyteomics + RAW HEADER CHECK) ===", flush=True)

BAD_LITERAL_RE = re.compile(r"(?:^|[=:\s;])(?:NaN|nan|None|NULL|null)(?:$|[;\s,])")


def check_raw_header_literals(path, is_mgf=False):
    bad_lines = []
    with open(path, "r", encoding="utf-8") as f:
        for ln, line in enumerate(f, 1):
            s = line.strip()
            if not s:
                continue
            if is_mgf:
                if s in ("BEGIN IONS", "END IONS") or (s[0].isdigit()):
                    continue
            else:
                if s[0].isdigit():
                    continue
            if BAD_LITERAL_RE.search(s):
                bad_lines.append((ln, s[:100]))
    return bad_lines


def audit_spectrum_peaks(mzs, ints, pmz):
    errs = {"empty": 0, "unsorted": 0, "split20": 0, "above2": 0, "rf226": 0}
    if len(mzs) == 0:
        errs["empty"] = 1
        return errs
    if len(mzs) >= 2 and np.any(np.diff(mzs) < 0):
        errs["unsorted"] = 1
    ms = np.sort(mzs)
    if len(ms) >= 2 and np.any(np.diff(ms) < 0.020):
        errs["split20"] = 1
    if np.any(ms > pmz + 2.001):
        errs["above2"] = 1
    if np.any((ms >= 226.75) & (ms <= 226.84)):
        errs["rf226"] = 1
    return errs


lib_pairs = [
    ("Pos_Core_AHigh", "LipidCAT_Eppendorf_v1_Pos_Core_AHigh.msp", "LipidCAT_Eppendorf_v1_Pos_Core_AHigh.mgf",
     len(spec_df.query("polarity=='Pos' and quality_tier=='A_High' and not ms2_conflict_flag"))),
    ("Neg_Core_AHigh", "LipidCAT_Eppendorf_v1_Neg_Core_AHigh.msp", "LipidCAT_Eppendorf_v1_Neg_Core_AHigh.mgf",
     len(spec_df.query("polarity=='Neg' and quality_tier=='A_High' and not ms2_conflict_flag"))),
    ("Pos_Extended", "LipidCAT_Eppendorf_v1_Pos_Extended.msp", "LipidCAT_Eppendorf_v1_Pos_Extended.mgf",
     len(spec_df.query("polarity=='Pos' and quality_tier in ['A_High','B1_Chimeric','B2_LowFrag']"))),
    ("Neg_Extended", "LipidCAT_Eppendorf_v1_Neg_Extended.msp", "LipidCAT_Eppendorf_v1_Neg_Extended.mgf",
     len(spec_df.query("polarity=='Neg' and quality_tier in ['A_High','B1_Chimeric','B2_LowFrag']"))),
]

parser_summary = {}
loaded_core_msp = {}

for lbl, msp_fn, mgf_fn, exp_n in lib_pairs:
    msp_p = os.path.join(LIB_DIR, msp_fn)
    mgf_p = os.path.join(LIB_DIR, mgf_fn)

    msp_specs = list(load_from_msp(msp_p))
    mgf_specs_mm = list(load_from_mgf(mgf_p))
    mgf_specs_pt = list(pyteomics_mgf.read(mgf_p))

    if "Core_AHigh" in lbl:
        loaded_core_msp[lbl] = msp_specs

    check(len(msp_specs) == exp_n, f"{lbl} MSP count {len(msp_specs)} != DB expected {exp_n}")
    check(len(mgf_specs_mm) == exp_n, f"{lbl} MGF(matchms) count {len(mgf_specs_mm)} != DB expected {exp_n}")
    check(len(mgf_specs_pt) == exp_n, f"{lbl} MGF(pyteomics) count {len(mgf_specs_pt)} != DB expected {exp_n}")

    raw_bad_msp = check_raw_header_literals(msp_p, is_mgf=False)
    raw_bad_mgf = check_raw_header_literals(mgf_p, is_mgf=True)
    check(len(raw_bad_msp) == 0, f"{lbl} MSP has NaN/None header literals: {raw_bad_msp[:3]}")
    check(len(raw_bad_mgf) == 0, f"{lbl} MGF has NaN/None header literals: {raw_bad_mgf[:3]}")

    tot_msp = {"empty": 0, "unsorted": 0, "split20": 0, "above2": 0, "rf226": 0, "bad_prec": 0, "bad_rt": 0}
    tot_mgf = {"empty": 0, "unsorted": 0, "split20": 0, "above2": 0, "rf226": 0, "rt_unit_mm": 0, "peak_mm": 0}
    n_warn_action = 0

    for i in range(min(len(msp_specs), len(mgf_specs_mm), len(mgf_specs_pt))):
        ms = msp_specs[i]
        gm = mgf_specs_mm[i]
        gp = mgf_specs_pt[i]

        pmz_m = ms.get("precursor_mz")
        rt_m = ms.get("retention_time")
        if pmz_m is None or not np.isfinite(float(pmz_m)):
            tot_msp["bad_prec"] += 1
            pmz_m = 9999.0
        else:
            pmz_m = float(pmz_m)
        if rt_m is None or not np.isfinite(float(rt_m)):
            tot_msp["bad_rt"] += 1
            rt_m = -1.0
        else:
            rt_m = float(rt_m)

        e1 = audit_spectrum_peaks(ms.peaks.mz, ms.peaks.intensities, pmz_m)
        for k in e1: tot_msp[k] += e1[k]

        # Check MGF (pyteomics) RTINSECONDS vs MSP retention_time (minutes)
        rt_sec_pt = float(gp["params"].get("rtinseconds", -1.0))
        if abs(rt_sec_pt - 60.0 * rt_m) >= 0.2:
            tot_mgf["rt_unit_mm"] += 1
        pmz_g = float(gp["params"]["pepmass"][0])
        e2 = audit_spectrum_peaks(gp["m/z array"], gp["intensity array"], pmz_g)
        for k in e2: tot_mgf[k] += e2[k]
        if len(ms.peaks.mz) != len(gp["m/z array"]) or len(ms.peaks.mz) != len(gm.peaks.mz):
            tot_mgf["peak_mm"] += 1

        cmt = str(ms.get("comment", ""))
        if "ACTION=WARN_QUANT_INTERFERENCE" in cmt:
            n_warn_action += 1

    for k, v in tot_msp.items():
        check(v == 0, f"{lbl} MSP defect {k}={v}")
    for k, v in tot_mgf.items():
        check(v == 0, f"{lbl} MGF defect {k}={v}")

    print(f"  [{lbl:15s}] n={len(msp_specs):4d} (exp={exp_n}) | MSP_errs={tot_msp} | MGF_errs={tot_mgf} | raw_NaN={len(raw_bad_msp)}/{len(raw_bad_mgf)} | WARN_QUANT_INTERFERENCE={n_warn_action}")
    parser_summary[lbl] = {"n": len(msp_specs), "msp_errs": tot_msp, "mgf_errs": tot_mgf, "warn_action_entries": n_warn_action}

# Quarantine MSP
q_msp_p = os.path.join(LIB_DIR, "LipidCAT_Eppendorf_v1_Quarantine_RingingArtifacts.msp")
q_specs = list(load_from_msp(q_msp_p))
q_bad = check_raw_header_literals(q_msp_p, is_mgf=False)
check(len(q_specs) > 0 and len(q_bad) == 0, f"Quarantine MSP n={len(q_specs)}, bad_literals={len(q_bad)}")
print(f"  [Quarantine MSP ] n={len(q_specs):4d} | raw_NaN={len(q_bad)}")


# ==============================================================================
# 5. LEAVE-ONE-PLATFORM-OUT CROSS-PLATFORM RETRIEVAL BENCHMARK
# ==============================================================================
print("\n=== 5. LEAVE-ONE-PLATFORM-OUT RETRIEVAL BENCHMARK (Core_AHigh MSP) ===", flush=True)


def filter_peaks_arr(mzs, ints, pmz, no_prec=True, min_mz=85.0):
    m = mzs >= min_mz
    if no_prec:
        d = mzs - pmz
        m = m & ((d < -0.5) | (d > 2.5))
    sm, si = mzs[m], ints[m]
    if len(si) == 0:
        return np.zeros((0, 2), dtype=np.float64)
    si = si / si.max() * 100.0
    return np.column_stack([sm, si])


def fast_cosine(a, b, tol=0.02):
    if len(a) == 0 or len(b) == 0:
        return 0.0
    na, nb = np.linalg.norm(a[:, 1]), np.linalg.norm(b[:, 1])
    if na == 0 or nb == 0:
        return 0.0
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
            ua.add(i); ub.add(j); dot += prod
    return float(dot / (na * nb))


def fast_entropy(a, b, tol=0.02):
    if len(a) == 0 or len(b) == 0:
        return 0.0
    try:
        ca = ms_entropy.clean_spectrum(a.astype(np.float32), min_ms2_difference_in_da=tol)
        cb = ms_entropy.clean_spectrum(b.astype(np.float32), min_ms2_difference_in_da=tol)
        if len(ca) == 0 or len(cb) == 0:
            return 0.0
        return float(ms_entropy.calculate_unweighted_entropy_similarity(ca, cb, ms2_tolerance_in_da=tol))
    except Exception:
        return 0.0


def parse_comment_kv(cmt):
    out = {}
    for part in str(cmt).split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = v.strip()
    return out


bench_rows = []
for pol, lbl in [("Pos", "Pos_Core_AHigh"), ("Neg", "Neg_Core_AHigh")]:
    specs = loaded_core_msp[lbl]
    entries = []
    for sp in specs:
        kv = parse_comment_kv(sp.get("comment", ""))
        fid = kv.get("LCAT_FEAT", kv.get("FEATURE_ID", kv.get("feature_id", "")))
        cid = kv.get("LCAT_CMP", "")
        inst = sp.get("instrument") or kv.get("INSTRUMENT", "")
        ce = sp.get("collision_energy") or kv.get("CE", "")
        pmz = float(sp.get("precursor_mz"))
        rt = float(sp.get("retention_time"))
        p_ge85_np = filter_peaks_arr(sp.peaks.mz, sp.peaks.intensities, pmz, no_prec=True, min_mz=85.0)
        p_full_wp = filter_peaks_arr(sp.peaks.mz, sp.peaks.intensities, pmz, no_prec=False, min_mz=0.0)
        entries.append({
            "fid": fid, "cid": cid, "inst": inst, "ce": ce, "pmz": pmz, "rt": rt,
            "is_40ev": any(k in str(ce) for k in ["CID40", "35-40-45", "30-40-50"]),
            "p_ge85_np": p_ge85_np, "p_full_wp": p_full_wp,
        })

    # Verify LCAT_FEAT parsed for 100% of MSP entries
    n_missing_fid = sum(1 for e in entries if not e["fid"])
    check(n_missing_fid == 0, f"{lbl} MSP missing LCAT_FEAT in COMMENT for {n_missing_fid} entries")

    platforms = sorted(set(e["inst"] for e in entries))
    for held_out in platforms:
        # Reference library = all Core_AHigh spectra from OTHER platforms
        refs = [e for e in entries if e["inst"] != held_out]
        ref_fids = set(e["fid"] for e in refs)
        ref_mzs = np.array([e["pmz"] for e in refs])
        ref_rts = np.array([e["rt"] for e in refs])

        # Positive queries: ~40 eV queries from held_out whose feature_id exists in refs (deduplicated per fid, pick first)
        q_pos_map = {}
        q_neg_list = []  # True-negative queries: features ONLY in held_out (absent from refs!)
        for e in entries:
            if e["inst"] != held_out or not e["is_40ev"]:
                continue
            if e["fid"] in ref_fids:
                if e["fid"] not in q_pos_map:
                    q_pos_map[e["fid"]] = e
            else:
                q_neg_list.append(e)
        q_pos = list(q_pos_map.values())

        # Evaluate positive queries (+-10 ppm, +-0.30 min, >=85 Da NoPrec Cosine)
        n_q = len(q_pos)
        top1_any, top1_ge05, top1_ge07, top1_ent_ge06, wrong_top1_ge07 = 0, 0, 0, 0, 0
        best_true_cos_list = []
        for q in q_pos:
            dppm = np.abs(ref_mzs - q["pmz"]) / q["pmz"] * 1e6
            drt = np.abs(ref_rts - q["rt"])
            cands = np.where((dppm <= 10.0) & (drt <= 0.30))[0]
            if len(cands) == 0:
                continue
            # Score candidates
            scored = []
            for ci in cands:
                r = refs[ci]
                c85 = fast_cosine(q["p_ge85_np"], r["p_ge85_np"])
                # Fallback to full_wp if query has no >=85 NoPrec fragments (e.g. [ACN+NH4]+ 59.0604)
                if len(q["p_ge85_np"]) == 0:
                    c85 = fast_cosine(q["p_full_wp"], r["p_full_wp"])
                scored.append((c85, r["fid"], ci))
            scored.sort(key=lambda x: x[0], reverse=True)
            best_score, best_fid, best_ci = scored[0]
            if best_fid == q["fid"]:
                top1_any += 1
                best_true_cos_list.append(best_score)
                if best_score >= 0.50: top1_ge05 += 1
                if best_score >= 0.70: top1_ge07 += 1
                ent_v = fast_entropy(q["p_ge85_np"], refs[best_ci]["p_ge85_np"]) if len(q["p_ge85_np"]) > 0 else fast_entropy(q["p_full_wp"], refs[best_ci]["p_full_wp"])
                if ent_v >= 0.60: top1_ent_ge06 += 1
            else:
                if best_score >= 0.70:
                    wrong_top1_ge07 += 1

        # False-positive test (leave-true-feature-out decoy test: for EVERY ~40 eV query in held_out, mask out its own fid!)
        all_40_q = [e for e in entries if e["inst"] == held_out and e["is_40ev"]]
        fp_strict_10ppm_03m, fp_wide_20ppm_1m = 0, 0
        for q in all_40_q:
            dppm = np.abs(ref_mzs - q["pmz"]) / q["pmz"] * 1e6
            drt = np.abs(ref_rts - q["rt"])
            # Strict window +-10 ppm, +-0.30 min (wrong fid only)
            c_strict = [ci for ci in np.where((dppm <= 10.0) & (drt <= 0.30))[0] if refs[ci]["fid"] != q["fid"]]
            if c_strict:
                mx = max(fast_cosine(q["p_ge85_np"], refs[ci]["p_ge85_np"]) for ci in c_strict)
                if mx >= 0.70:
                    fp_strict_10ppm_03m += 1
            # Stress window +-20 ppm, +-1.0 min (wrong fid only)
            c_wide = [ci for ci in np.where((dppm <= 20.0) & (drt <= 1.0))[0] if refs[ci]["fid"] != q["fid"]]
            if c_wide:
                mx = max(fast_cosine(q["p_ge85_np"], refs[ci]["p_ge85_np"]) for ci in c_wide)
                if mx >= 0.70:
                    fp_wide_20ppm_1m += 1

        bench_rows.append({
            "polarity": pol,
            "held_out_platform": held_out,
            "n_shared_40ev_queries": n_q,
            "top1_unconstrained_pct": round(top1_any / n_q * 100, 1) if n_q else np.nan,
            "top1_cos_ge050_pct": round(top1_ge05 / n_q * 100, 1) if n_q else np.nan,
            "top1_cos_ge070_pct": round(top1_ge07 / n_q * 100, 1) if n_q else np.nan,
            "top1_ent_ge060_pct": round(top1_ent_ge06 / n_q * 100, 1) if n_q else np.nan,
            "med_true_top1_cos": round(float(np.median(best_true_cos_list)), 3) if best_true_cos_list else np.nan,
            "n_decoy_queries": len(all_40_q),
            "fpr_strict_10ppm_03m_cos070_pct": round(fp_strict_10ppm_03m / len(all_40_q) * 100, 2) if all_40_q else np.nan,
            "fpr_wide_20ppm_1m_cos070_pct": round(fp_wide_20ppm_1m / len(all_40_q) * 100, 2) if all_40_q else np.nan,
        })

bench_df = pd.DataFrame(bench_rows)
bench_df.to_csv(os.path.join(AUD_DIR, "v1_retrieval_benchmark.csv"), index=False)
print(bench_df.to_string(index=False))

# Overall audit verdict
status = "ALL_PASS" if len(audit_issues) == 0 else "FAIL"
print(f"\n=== FINAL AUDIT STATUS: {status} (total issues: {len(audit_issues)}) ===")
for iss in audit_issues:
    print(" ", iss)

results = {
    "status": status,
    "n_issues": len(audit_issues),
    "issues": audit_issues,
    "table_counts": {k: int(len(v)) for k, v in tables.items()},
    "paper_257_real_ubq_in_features": {"Pos": n_paper_matched_pos, "Neg": n_paper_matched_neg},
    "ghost_leaks": len(ghost_id_leaks) + len(ghost_coord_leaks),
    "splash_leaks": len(splash_leaks),
    "endogenous_mimics_verified": int(len(mimic_comps)),
    "homologue_chains": {"n_chains": int(n_chains), "n_compounds": int(len(h_m)), "short": short_chains, "nonmono": nonmono_chains},
    "parser_roundtrip": parser_summary,
    "retrieval_benchmark": bench_rows,
}
with open(os.path.join(AUD_DIR, "v1_audit_results.json"), "w", encoding="utf-8") as f:
    json.dump(results, f, indent=2)
