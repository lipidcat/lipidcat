"""Reference values for the engine tests, computed with the project's own Python code.

`prep_vec` and `fast_cos` are taken from the source of ref_db/audit/audit_v0_3_2.py, so the
TypeScript engine is compared with the code that produced the published benchmark.

Output (tests/.local, not in Git):
  cosine_reference.json   scores of random and same-feature spectrum pairs
  serum_pos.csv, serum_neg.csv, serum_reference.json   real serum tables, only if present
  decoys_pos.msp, decoys_neg.msp   biological lipid decoys, only if present
"""
from __future__ import annotations

import ast
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / ".local"
AUDIT = ROOT / "ref_db/audit/audit_v0_3_2.py"
PILOT = ROOT / "processed_data/exploration/03_pilot_feasibility"


def audit_functions() -> dict:
    tree = ast.parse(AUDIT.read_text(encoding="utf-8"))
    wanted = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in {"prep_vec", "fast_cos"}]
    assert len(wanted) == 2
    scope: dict = {"np": np}
    exec(compile(ast.Module(body=wanted, type_ignores=[]), str(AUDIT), "exec"), scope)  # noqa: S102
    return scope


def cosine_reference() -> None:
    fn = audit_functions()
    spec = pd.read_parquet(ROOT / "ref_db/tables/spectra.parquet")
    peaks = {i: np.array(json.loads(p), dtype=float).reshape(-1, 2) for i, p in zip(spec.spectrum_id, spec.peaks_json)}
    pmz = dict(zip(spec.spectrum_id, spec.precursor_mz))
    rng = np.random.default_rng(7)
    pairs: list[tuple[str, str]] = []
    groups = [g.spectrum_id.tolist() for _, g in spec.groupby("feature_id") if len(g) > 1]
    for k in rng.choice(len(groups), 1500, replace=False):
        a, b = rng.choice(groups[k], 2, replace=False)
        pairs.append((a, b))
    ids = spec.sort_values("precursor_mz").spectrum_id.tolist()
    for k in rng.choice(len(ids) - 5, 1500, replace=False):
        pairs.append((ids[k], ids[k + int(rng.integers(1, 5))]))
    rows = []
    for a, b in pairs:
        row = [a, b]
        for low in (50.0, 85.0):
            va = fn["prep_vec"](peaks[a][:, 0], peaks[a][:, 1], pmz[a], True, low)
            vb = fn["prep_vec"](peaks[b][:, 0], peaks[b][:, 1], pmz[b], True, low)
            row.append(fn["fast_cos"](va, vb))
        rows.append(row)
    (OUT / "cosine_reference.json").write_text(json.dumps(rows), encoding="utf-8")
    print(f"cosine pairs: {len(rows)}")


def serum_reference() -> None:
    src = PILOT / "serum_pilot"
    if not src.exists():
        return
    feat = pd.read_parquet(ROOT / "ref_db/tables/features.parquet")
    ref = {}
    for pol in ("Pos", "Neg"):
        s = pd.read_parquet(src / f"serum_{pol.lower()}_aligned_ms1.parquet")
        s = s[s.n_reps >= 3].reset_index(drop=True)
        s[["serum_feature_id", "mz", "rt_min", "intensity_max"]].to_csv(OUT / f"serum_{pol.lower()}.csv", index=False)
        f = feat[feat.polarity == pol]
        mz, rt = f.canonical_mz.to_numpy(), f.canonical_rt_dionex_min.to_numpy()
        any_mz, any_rt = 0, 0
        for m, t in zip(s.mz, s.rt_cal_dionex_min):
            near = np.abs((m - mz) / mz * 1e6) <= 10
            any_mz += bool(near.any())
            any_rt += bool((near & (np.abs(rt - t) <= 0.30)).any())
        ref[pol] = {"rows": len(s), "mz": int(any_mz), "mz_rt": int(any_rt),
                    "rt_cal": [round(float(v), 6) for v in s.rt_cal_dionex_min]}
        print(pol, {k: v for k, v in ref[pol].items() if k != "rt_cal"})
    cal = pd.read_csv(src / "rt_shift_calibration.csv")
    ref["calibration"] = json.loads(cal.to_json(orient="records"))
    (OUT / "serum_reference.json").write_text(json.dumps(ref), encoding="utf-8")


def decoys() -> None:
    src = PILOT / "decoy_benchmark"
    for pol in ("pos", "neg"):
        f = src / f"curated_biological_lipid_decoys_{pol}.msp"
        if f.exists():
            shutil.copyfile(f, OUT / f"decoys_{pol}.msp")
            print("copied", f.name)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    cosine_reference()
    serum_reference()
    decoys()
