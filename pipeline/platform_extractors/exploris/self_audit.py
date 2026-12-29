import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os
import json
import numpy as np
import pandas as pd

BASE = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/exploris")
STEP1 = os.path.join(BASE, "step1_inventory_qc")
STEP2 = os.path.join(BASE, "step2_ms1")
STEP3 = os.path.join(BASE, "step3_ms2")
STEP4 = os.path.join(BASE, "step4_cross_lc_compare")


def parse_msp(path):
    entries = []
    cur = None
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                if cur is not None:
                    entries.append(cur)
                    cur = None
                continue
            if s.startswith("NAME:"):
                cur = {"name": s.split(":", 1)[1].strip(), "peaks": []}
            elif cur is not None and ":" in s and not s[0].isdigit():
                k, v = s.split(":", 1)
                cur[k.strip()] = v.strip()
            elif cur is not None:
                parts = s.split()
                if len(parts) >= 2:
                    cur["peaks"].append((float(parts[0]), float(parts[1])))
    if cur is not None:
        entries.append(cur)
    return entries


def main():
    errors = []
    report = {"checks": {}}

    # 1. Step 1 inventory check
    inv = pd.read_csv(os.path.join(STEP1, "exploris_136_inventory.csv"))
    blk = pd.read_csv(os.path.join(STEP1, "exploris_17_blanks_apr2026_inventory.csv"))
    if len(inv) != 136:
        errors.append(f"Step 1 inventory rows={len(inv)} != 136")
    if int(inv["is_empty"].sum()) != 1:
        errors.append(f"Step 1 empty count={inv['is_empty'].sum()} != 1")
    if len(blk) != 17:
        errors.append(f"Step 1 blank rows={len(blk)} != 17")
    report["checks"]["step1_inventory"] = {"n_eppendorf": len(inv), "n_empty": int(inv["is_empty"].sum()), "n_apr2026_blanks": len(blk)}

    # 2. Step 2 MS1 check
    pos_ms1 = pd.read_parquet(os.path.join(STEP2, "exploris_pos_aligned_ms1.parquet"))
    neg_ms1 = pd.read_parquet(os.path.join(STEP2, "exploris_neg_aligned_ms1.parquet"))
    pos_gap = int(((pos_ms1["mz"] >= 212.0) & (pos_ms1["mz"] < 219.0)).sum())
    if pos_gap != 0:
        errors.append(f"Pos windowed MS1 has {pos_gap} unexpected features in [212-219] gap")
    if not (pos_ms1["blank_status"] == "NO_PAIRED_NOV2024_BLANKS").all():
        errors.append("Pos MS1 blank_status mismatch")
    if not (neg_ms1["blank_status"] == "NO_PAIRED_NOV2024_BLANKS").all():
        errors.append("Neg MS1 blank_status mismatch")
    report["checks"]["step2_ms1"] = {
        "pos_aligned_rows": len(pos_ms1),
        "neg_aligned_rows": len(neg_ms1),
        "pos_gap_212_219_rows": pos_gap,
        "blank_status_verified": True,
    }

    # 3. Step 3 MS2 libraries full parity & artifact audit (.parquet, .csv, .msp)
    s3_json = json.load(open(os.path.join(STEP3, "step3_ms2_summary.json")))
    lib_checks = {}
    for lib in [
        "exploris_pos_e27_targeted_shcd_library",
        "exploris_pos_e30_targeted_shcd_library",
        "exploris_pos_master_targeted_shcd_library",
        "exploris_neg_e27_targeted_shcd_library",
    ]:
        pq = pd.read_parquet(os.path.join(STEP3, f"{lib}.parquet"))
        csv = pd.read_csv(os.path.join(STEP3, f"{lib}.csv"))
        msp = parse_msp(os.path.join(STEP3, f"{lib}.msp"))

        if len(pq) != len(csv):
            errors.append(f"{lib}: parquet ({len(pq)}) != csv ({len(csv)})")
        n_nonempty = int((pq["n_fragments"] > 0).sum())
        if len(msp) != n_nonempty:
            errors.append(f"{lib}: msp ({len(msp)}) != non-empty parquet ({n_nonempty})")

        tcounts = pq["quality_tier"].value_counts().to_dict()
        if sum(tcounts.values()) != len(pq):
            errors.append(f"{lib}: tier sum mismatch")
        if tcounts != {k: v for k, v in s3_json[lib]["tier_counts"].items() if v > 0}:
            errors.append(f"{lib}: tier counts differ from summary JSON")

        # Audit parquet spectra
        pq_split20 = pq_above2 = pq_rf226 = pq_ahigh_bad = 0
        n_59_dom = 0
        for _, r in pq.iterrows():
            pks = json.loads(r["consensus_ms2"])
            pmz = float(r["precursor_mz"])
            mzs = sorted(p[0] for p in pks)
            if any(m > pmz + 2.0001 for m in mzs):
                pq_above2 += 1
            if any((mzs[k + 1] - mzs[k]) < 0.0199 for k in range(len(mzs) - 1)):
                pq_split20 += 1
            if any(226.68 <= m <= 226.92 for m in mzs):
                pq_rf226 += 1
            if r["quality_tier"] == "A_High":
                if (pd.notna(r["precursor_purity"]) and r["precursor_purity"] < 0.70) or bool(r["low_frag_flag"]) or bool(r.get("sched_rt_missed_apex", False)) or float(r["max_ms2_bp"]) < 5000.0 or len(pks) < 2:
                    pq_ahigh_bad += 1
                tot_i = sum(p[1] for p in pks)
                i59 = sum(p[1] for p in pks if abs(p[0] - 59.0609) <= 0.015)
                if tot_i > 0 and i59 / tot_i > 0.50:
                    n_59_dom += 1

        # Audit parsed MSP spectra directly
        msp_split20 = msp_above2 = msp_rf226 = msp_num_mismatch = 0
        for e in msp:
            pmz = float(e["PRECURSORMZ"])
            pks = e["peaks"]
            if len(pks) != int(e["Num Peaks"]):
                msp_num_mismatch += 1
            mzs = sorted(p[0] for p in pks)
            if any(m > pmz + 2.0001 for m in mzs):
                msp_above2 += 1
            if any((mzs[k + 1] - mzs[k]) < 0.0199 for k in range(len(mzs) - 1)):
                msp_split20 += 1
            if any(226.68 <= m <= 226.92 for m in mzs):
                msp_rf226 += 1

        for metric_name, val in [
            ("pq_split20", pq_split20), ("pq_above2", pq_above2), ("pq_rf226", pq_rf226), ("pq_ahigh_bad", pq_ahigh_bad),
            ("msp_split20", msp_split20), ("msp_above2", msp_above2), ("msp_rf226", msp_rf226), ("msp_num_mismatch", msp_num_mismatch),
        ]:
            if val != 0:
                errors.append(f"{lib}: {metric_name}={val} != 0")

        lib_checks[lib] = {
            "n_rows": len(pq), "n_msp": len(msp), "tiers": tcounts,
            "pq_split20": pq_split20, "pq_above2": pq_above2, "pq_rf226": pq_rf226, "pq_ahigh_bad": pq_ahigh_bad,
            "msp_split20": msp_split20, "msp_above2": msp_above2, "msp_rf226": msp_rf226, "msp_num_mismatch": msp_num_mismatch,
            "n_ahigh_gt50pct_59p0609": n_59_dom,
        }
    report["checks"]["step3_ms2"] = lib_checks

    # 4. Step 4 checks (Paper 204+64 split, ghost audit agreement)
    s4_json = json.load(open(os.path.join(STEP4, "step4_summary.json")))
    p_ubq = pd.read_csv(os.path.join(STEP4, "paper_204pos_ubq_exploris_recall.csv"))
    n_ubq = pd.read_csv(os.path.join(STEP4, "paper_64neg_ubq_exploris_recall.csv"))
    gh = pd.read_csv(os.path.join(STEP4, "bruker_ringing_ghosts_exploris_audit.csv"))

    if len(p_ubq) != 204 or len(n_ubq) != 64:
        errors.append(f"Paper UBQ split mismatch: Pos={len(p_ubq)}, Neg={len(n_ubq)}")
    pos_gh_v = int(gh.loc[gh["polarity"] == "Pos", "vanished_on_orbitrap"].sum())
    neg_gh_v = int(gh.loc[gh["polarity"] == "Neg", "vanished_on_orbitrap"].sum())
    if pos_gh_v != s4_json["ringing_ghosts_audit"]["pos_10_vanished_count"]:
        errors.append("Pos ghost CSV vs JSON mismatch")
    if bool(neg_gh_v == 1) != s4_json["ringing_ghosts_audit"]["neg_P0164_vanished"]:
        errors.append("Neg ghost CSV vs JSON mismatch")

    report["checks"]["step4_cross_lc"] = {
        "paper_pos_rows": len(p_ubq),
        "paper_neg_rows": len(n_ubq),
        "pos_ghosts_vanished": f"{pos_gh_v}/10",
        "neg_P0164_vanished": f"{neg_gh_v}/1",
        "csv_json_consistent": True,
    }

    report["status"] = "ALL_PASS" if not errors else "FAIL"
    report["errors"] = errors
    out_p = os.path.join(BASE, "self_audit_report.json")
    with open(out_p, "w") as f:
        json.dump(report, f, indent=2)

    print(json.dumps(report, indent=2))
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
