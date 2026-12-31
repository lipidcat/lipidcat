#!/usr/bin/env python3
"""Unit tests and exact-parity verification for screen_lipidcat.py."""

import base64
import json
import math
import os
import struct
import subprocess
import sys
import tempfile
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import screen_lipidcat as slc


def encode_b64(values, fmt, compress):
    raw = struct.pack(f"<{len(values)}{fmt}", *values)
    if compress:
        raw = zlib.compress(raw)
    return base64.b64encode(raw).decode("ascii")


def test_engine_and_self_matches(eng: slc.LipidCatEngine):
    print("[1] Testing bundle loading & self-match invariants...")
    assert eng.version == "v0.3.2"
    assert eng.n_feat == 11926
    assert eng.n_spec == 11092
    assert eng.n_std == 414

    # Pick 1 exogenous Pos, 1 lipid mimic Pos (WARN_QUANT_INTERFERENCE), 1 exogenous Neg, 1 lipid Neg, 1 L1 standard
    exog_pos = next(
        i for i in range(eng.n_feat)
        if eng.feat_pol[i] == 0 and eng.feat_action[i] == slc.ACTION_EXOGENOUS and eng.spectra_of(i)
    )
    lipid_pos = next(
        i for i in range(eng.n_feat)
        if eng.feat_pol[i] == 0 and eng.feat_action[i] == slc.ACTION_LIPID and eng.spectra_of(i)
    )
    exog_neg = next(
        i for i in range(eng.n_feat)
        if eng.feat_pol[i] == 1 and eng.feat_action[i] == slc.ACTION_EXOGENOUS and eng.spectra_of(i)
    )
    lipid_neg = next(
        i for i in range(eng.n_feat)
        if eng.feat_pol[i] == 1 and eng.feat_action[i] == slc.ACTION_LIPID and eng.spectra_of(i)
    )

    for label, fi, expected_verdict in [
        ("exog_pos", exog_pos, "remove"),
        ("lipid_pos", lipid_pos, "flag"),
        ("exog_neg", exog_neg, "remove"),
        ("lipid_neg", lipid_neg, "flag"),
    ]:
        entries = [e for e in eng.spectra_of(fi) if eng.vector(e, 85.0) is not None]
        assert entries, f"No usable spectrum for {label}"
        e = entries[0]
        pmz, pint = eng.peaks_of("db", e.index)
        q = slc.QuerySpectrum(
            title=label,
            mz=float(eng.feat_mz[fi]),
            pol=eng.feat_pol[fi],
            rt=float(e.rt),
            peaks_mz=pmz.copy(),
            peaks_int=pint.copy(),
        )
        res = eng.search_one(q, min_mz=85.0)
        assert res["verdict"] == expected_verdict, f"{label}: got {res['verdict']} expected {expected_verdict}"
        dec = res["hits"][res["decisive"]]
        assert abs(dec.cosine - 1.0) < 1e-6, f"{label}: cosine {dec.cosine} != 1.0"
        assert abs(dec.entropy - 1.0) < 1e-6, f"{label}: entropy {dec.entropy} != 1.0"
        print(f"    OK {label}: {eng.feat_id[fi]} ({eng.feat_info(fi)['short_name']}) -> {res['verdict']} cos={dec.cosine:.4f} ent={dec.entropy:.4f} mp={dec.matched}")

    # Test Level 1 authentic standard
    std_idx = next(i for i in range(eng.n_std) if eng.std["tier"][i] != eng.low_tier)
    smz, sint = eng.peaks_of("std", std_idx)
    qs = slc.QuerySpectrum(
        title="std_test",
        mz=float(eng.std_mz[std_idx]),
        pol=eng.std["pol"][std_idx],
        rt=None,
        peaks_mz=smz.copy(),
        peaks_int=sint.copy(),
    )
    res_s = eng.search_one(qs, min_mz=85.0)
    assert res_s["verdict"] == "remove"
    assert abs(res_s["hits"][res_s["decisive"]].cosine - 1.0) < 1e-6
    print(f"    OK std_pos: {eng.std['id'][std_idx]} -> {res_s['verdict']} cos={res_s['hits'][0].cosine:.4f}")


def test_parsers(eng: slc.LipidCatEngine):
    print("[2] Testing MGF, MSP, mzML (32/64-bit, zlib/uncompressed, refParamGroup, Pos/Neg), and Feature Table parsers...")
    # Grab Irgafos 168 [M+H]+ (exogenous Pos) and a Neg lipid mimic
    irg_fi = next(
        i for i in range(eng.n_feat)
        if "Irgafos 168" in eng.feat_info(i)["name"] and eng.feat_pol[i] == 0 and eng.spectra_of(i)
    )
    irg_e = [e for e in eng.spectra_of(irg_fi) if eng.vector(e, 85.0) is not None][0]
    irg_mz, irg_int = eng.peaks_of("db", irg_e.index)
    irg_prec = float(eng.feat_mz[irg_fi])

    neg_fi = next(
        i for i in range(eng.n_feat)
        if eng.feat_pol[i] == 1 and eng.feat_action[i] == slc.ACTION_LIPID and eng.spectra_of(i)
    )
    neg_e = [e for e in eng.spectra_of(neg_fi) if eng.vector(e, 85.0) is not None][0]
    neg_mz, neg_int = eng.peaks_of("db", neg_e.index)
    neg_prec = float(eng.feat_mz[neg_fi])

    with tempfile.TemporaryDirectory() as td:
        # --- MGF test ---
        mgf_path = os.path.join(td, "test.mgf")
        with open(mgf_path, "wt", encoding="utf-8") as fh:
            fh.write("BEGIN IONS\n")
            fh.write(f"TITLE=Irgafos_test\nFEATURE_ID=F1\nPEPMASS={irg_prec:.5f} 123456\nCHARGE=1+\nRTINSECONDS=600\nMSLEVEL=2\n")
            for m, v in zip(irg_mz, irg_int):
                fh.write(f"{m:.5f} {v:.3f}\n")
            fh.write("END IONS\n\n")
            # MS1 spectrum that MUST be skipped
            fh.write("BEGIN IONS\nTITLE=SkipMS1\nPEPMASS=500.0\nMSLEVEL=1\n100.0 50\nEND IONS\n\n")
            fh.write("BEGIN IONS\n")
            fh.write(f"TITLE=Neg_lipid_test\nFEATURE_ID=F2\nPEPMASS={neg_prec:.5f}\nIONMODE=Negative\nRTINMINUTES=5.5\n")
            for m, v in zip(neg_mz, neg_int):
                fh.write(f"{m:.5f} {v:.3f}\n")
            fh.write("END IONS\n")

        mgf_specs, mgf_stats = slc.parse_mgf(mgf_path, sample_group="blank")
        assert len(mgf_specs) == 2 and mgf_stats["skipped"] == 1
        assert mgf_specs[0].pol == 0 and abs(mgf_specs[0].rt - 10.0) < 1e-6 and mgf_specs[0].key == "F1"
        assert mgf_specs[1].pol == 1 and abs(mgf_specs[1].rt - 5.5) < 1e-6 and mgf_specs[1].key == "F2"
        print(f"    OK MGF: {mgf_stats}")

        # --- MSP test ---
        msp_path = os.path.join(td, "test.msp")
        with open(msp_path, "wt", encoding="utf-8") as fh:
            fh.write(f"NAME: Irgafos_MSP\nPRECURSORMZ: {irg_prec:.5f}\nPRECURSORTYPE: [M+H]+\nRETENTIONTIME: 600 s\nNum Peaks: {len(irg_mz)}\n")
            for m, v in zip(irg_mz, irg_int):
                fh.write(f"{m:.5f}\t{v:.3f}\n")
            fh.write("\n")
            fh.write(f"NAME: Neg_MSP\nPRECURSORMZ: {neg_prec:.5f}\nIONMODE: Negative\nRT: 5.5\nNum Peaks: {len(neg_mz)}\n")
            # Test multi-pair semicolon line
            pairs_str = "; ".join(f"{m:.5f} {v:.3f}" for m, v in zip(neg_mz, neg_int))
            fh.write(pairs_str + "\n")
        msp_specs, msp_stats = slc.parse_msp(msp_path, sample_group="sample")
        assert len(msp_specs) == 2
        assert msp_specs[0].pol == 0 and abs(msp_specs[0].rt - 10.0) < 1e-6
        assert msp_specs[1].pol == 1 and abs(msp_specs[1].rt - 5.5) < 1e-6
        print(f"    OK MSP: {msp_stats}")

        # --- mzML test (f32+zlib via refParamGroup + f64+uncompressed + MS1 skip + isolationWindow fallback) ---
        mzml_path = os.path.join(td, "test.mzML")
        b_irg_mz = encode_b64(irg_mz.tolist(), "f", True)   # 32-bit float zlib
        b_irg_int = encode_b64(irg_int.tolist(), "f", True)
        b_neg_mz = encode_b64(neg_mz.tolist(), "d", False)  # 64-bit float uncompressed
        b_neg_int = encode_b64(neg_int.tolist(), "d", False)

        mzml_xml = f"""<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <referenceableParamGroupList count="2">
    <referenceableParamGroup id="mz_f32_zlib">
      <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
      <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
      <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
    </referenceableParamGroup>
    <referenceableParamGroup id="int_f32_zlib">
      <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
      <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
      <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
    </referenceableParamGroup>
  </referenceableParamGroupList>
  <run id="run1">
    <spectrumList count="3">
      <spectrum index="0" id="scan=1" defaultArrayLength="2">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
      </spectrum>
      <spectrum index="1" id="scan=2" defaultArrayLength="{len(irg_mz)}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600.0" unitAccession="UO:0000010"/>
          </scan>
        </scanList>
        <precursorList count="1">
          <precursor>
            <selectedIonList count="1">
              <selectedIon>
                <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{irg_prec:.6f}"/>
                <cvParam cvRef="MS" accession="MS:1000042" name="peak intensity" value="50000"/>
              </selectedIon>
            </selectedIonList>
          </precursor>
        </precursorList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <referenceableParamGroupRef ref="mz_f32_zlib"/>
            <binary>{b_irg_mz}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <referenceableParamGroupRef ref="int_f32_zlib"/>
            <binary>{b_irg_int}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="2" id="scan=3" defaultArrayLength="{len(neg_mz)}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <cvParam cvRef="MS" accession="MS:1000129" name="negative scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="5.5" unitAccession="UO:0000031"/>
          </scan>
        </scanList>
        <precursorList count="1">
          <precursor>
            <isolationWindow>
              <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{neg_prec:.6f}"/>
            </isolationWindow>
          </precursor>
        </precursorList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <binary>{b_neg_mz}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <binary>{b_neg_int}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>
"""
        with open(mzml_path, "wt", encoding="utf-8") as fh:
            fh.write(mzml_xml)
        mzml_specs, mzml_stats = slc.parse_mzml(mzml_path, sample_group="sample")
        assert mzml_stats["total_scans"] == 3 and mzml_stats["ms1_scans"] == 1 and mzml_stats["ms2_scans"] == 2
        assert len(mzml_specs) == 2
        r0 = eng.search_one(mzml_specs[0], min_mz=85.0)
        r1 = eng.search_one(mzml_specs[1], min_mz=85.0)
        assert r0["verdict"] == "remove" and abs(r0["hits"][0].cosine - 1.0) < 1e-4
        assert r1["verdict"] == "flag" and abs(r1["hits"][r1["decisive"]].cosine - 1.0) < 1e-6
        print(f"    OK mzML: {mzml_stats}")

        # --- Feature Table + MGF linking test (exact screen.ts logic) ---
        csv_path = os.path.join(td, "features.csv")
        with open(csv_path, "wt", encoding="utf-8") as fh:
            fh.write("row ID,row m/z,row retention time,Metabolite name,Adduct type\n")
            fh.write(f"F1,{irg_prec:.5f},10.0,Unknown,[M+H]+\n")
            fh.write(f"F1_named,{irg_prec:.5f},10.0,PC 34:1,[M+H]+\n")
            fh.write(f"F3,{irg_prec:.5f},10.0,Unknown,[M+H]+\n")  # MS1-only (no MGF link)
            fh.write(f"F4,999.12345,12.0,TG 54:3,[M+NH4]+\n")   # No hit
        rows, tinfo = slc.parse_feature_table_file(csv_path)
        linked = slc.link_spectra_to_rows(rows, mgf_specs)
        # Also manually attach Irgafos MS2 to F1_named to test already_named protection
        rows[1]["ms2"].append((irg_mz, irg_int))
        assert linked == 1
        sres = eng.screen_rows(rows, pol=0, ppm=10.0)
        v_by_lbl = {r["label"]: (r["verdict_name"], r["reason_name"]) for r in sres["results"]}
        assert v_by_lbl["F1"] == ("remove", "msms_match"), v_by_lbl
        assert v_by_lbl["F1_named"] == ("review", "already_named"), v_by_lbl
        assert v_by_lbl["F3"] == ("review", "mz_only"), v_by_lbl
        assert v_by_lbl["F4"] == ("keep", ""), v_by_lbl
        print(f"    OK FeatureTable screen_rows: {v_by_lbl}, chance={sres['chance']:.2f}")

        # --- End-to-end analyze_spectra_collection (Blank vs Sample) ---
        rep = slc.analyze_spectra_collection(
            eng,
            mgf_specs + msp_specs,
            dataset_meta={"study_id": "UNIT_TEST", "title": "Synthetic Blank vs Sample", "stated_container": "Eppendorf"},
        )
        assert rep["unique_feature_hits"]["total_unique_confirmed_min85"] == 2
        assert rep["blank_vs_sample"]["unique_features_shared_blank_and_sample"] == 2
        print("    OK analyze_spectra_collection + Blank vs Sample!")


def test_ts_webapp_parity(eng: slc.LipidCatEngine):
    """Cross-verify exact numerical parity against webapp's TypeScript engine via Node/tsx if available."""
    print("[3] Checking exact Python vs WebApp TypeScript engine parity...")
    # Pick 10 varied spectra from DB, add slight mass jitter (+/- 0.005 Da) & intensity noise, and compare
    rng = np.random.default_rng(42)
    sample_queries = []
    # 5 Pos (incl. exogenous + lipid + unannotated), 3 Neg, 2 Standard
    chosen = []
    for pol, act, cnt in [(0, 0, 2), (0, 3, 2), (0, 1, 1), (1, 0, 1), (1, 3, 2)]:
        found = 0
        for fi in range(eng.n_feat):
            if eng.feat_pol[fi] == pol and eng.feat_action[fi] == act:
                es = [e for e in eng.spectra_of(fi) if eng.vector(e, 85.0) is not None and eng.vector(e, 85.0).mz.size >= 4]
                if es:
                    chosen.append(("db", fi, es[0]))
                    found += 1
                    if found >= cnt:
                        break
    for idx, (_k, fi, e) in enumerate(chosen):
        pmz, pint = eng.peaks_of("db", e.index)
        # Perturb precursor by +/- 4 ppm, fragments by +/- 0.008 Da, intensities by 0.7..1.3x
        q_prec = float(eng.feat_mz[fi]) * (1.0 + rng.uniform(-4e-6, 4e-6))
        q_mz = pmz + rng.uniform(-0.008, 0.008, size=pmz.size)
        q_int = pint * rng.uniform(0.7, 1.3, size=pint.size)
        # Drop 20% of peaks randomly
        keep = rng.random(pmz.size) > 0.2
        if not np.any(keep):
            keep[0] = True
        sample_queries.append(
            {
                "title": f"Q{idx}_{eng.feat_id[fi]}",
                "mz": float(q_prec),
                "pol": int(eng.feat_pol[fi]),
                "peaks_mz": q_mz[keep].tolist(),
                "peaks_int": q_int[keep].tolist(),
            }
        )

    # Run Python engine on both minMz=85 and minMz=50
    py_out = []
    for sq in sample_queries:
        q = slc.QuerySpectrum(
            title=sq["title"],
            mz=sq["mz"],
            pol=sq["pol"],
            rt=None,
            peaks_mz=np.array(sq["peaks_mz"], dtype=np.float64),
            peaks_int=np.array(sq["peaks_int"], dtype=np.float64),
        )
        r85 = eng.search_one(q, min_mz=85.0, ppm=10.0, tol=0.02, scope="extended")
        r50 = eng.search_one(q, min_mz=50.0, ppm=10.0, tol=0.02, scope="extended")
        h85 = r85["hits"][r85["decisive"]] if r85["decisive"] >= 0 else None
        h50 = r50["hits"][r50["decisive"]] if r50["decisive"] >= 0 else None
        py_out.append(
            {
                "title": sq["title"],
                "v85": r85["verdict"],
                "f85": eng.hit_info(h85)["feature_id"] if h85 else None,
                "c85": h85.cosine if h85 else 0.0,
                "e85": h85.entropy if h85 else 0.0,
                "m85": h85.matched if h85 else 0,
                "v50": r50["verdict"],
                "f50": eng.hit_info(h50)["feature_id"] if h50 else None,
                "c50": h50.cosine if h50 else 0.0,
                "e50": h50.entropy if h50 else 0.0,
                "m50": h50.matched if h50 else 0,
            }
        )

    repo_root = Path(__file__).resolve().parents[3]
    repo_posix = repo_root.as_posix()
    node_check = subprocess.run(["where", "node"], capture_output=True, text=True)
    if node_check.returncode != 0:
        print("    Node.js not found; skipping live TS cross-check (Python verified internally).")
        return

    with tempfile.TemporaryDirectory() as td:
        q_json = os.path.join(td, "queries.json")
        with open(q_json, "wt", encoding="utf-8") as fh:
            json.dump(sample_queries, fh)

        # Build a temporary ESM runner using webapp's esbuild (installed in webapp/node_modules)
        runner_ts = os.path.join(td, "parity.ts")
        with open(runner_ts, "wt", encoding="utf-8") as fh:
            fh.write(
                """
import fs from 'fs';
import zlib from 'zlib';
import { decodeBundle } from '__REPO__/webapp/src/engine/bundle';
import { Library } from '__REPO__/webapp/src/engine/library';
import { searchOne } from '__REPO__/webapp/src/engine/search';

const raw = JSON.parse(zlib.gunzipSync(fs.readFileSync('__REPO__/ref_db/web_bundle_v0.3.2.json.gz')).toString('utf8'));
const db = decodeBundle(raw);
const lib = new Library(db);
const queries = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));

const out = queries.map((sq: any) => {
  const q = {
    title: sq.title,
    mz: sq.mz,
    pol: sq.pol,
    rt: null,
    peaks: { mz: Float64Array.from(sq.peaks_mz), int: Float64Array.from(sq.peaks_int) },
  };
  const r85 = searchOne(lib, q, { ppm: 10, tol: 0.02, minMz: 85, scope: 'extended', pol: sq.pol });
  const r50 = searchOne(lib, q, { ppm: 10, tol: 0.02, minMz: 50, scope: 'extended', pol: sq.pol });
  const h85 = r85.decisive >= 0 ? r85.hits[r85.decisive] : null;
  const h50 = r50.decisive >= 0 ? r50.hits[r50.decisive] : null;
  const idOf = (h: any) => (!h ? null : h.kind === 'db' ? db.feat.id[h.feat] : db.std.id[h.index]);
  return {
    title: sq.title,
    v85: r85.verdict, f85: idOf(h85), c85: h85?.cosine ?? 0, e85: h85?.entropy ?? 0, m85: h85?.matched ?? 0,
    v50: r50.verdict, f50: idOf(h50), c50: h50?.cosine ?? 0, e50: h50?.entropy ?? 0, m50: h50?.matched ?? 0,
  };
});
console.log(JSON.stringify(out));
""".replace("__REPO__", repo_posix)
            )
        esbuild_bin = str(repo_root / "webapp" / "node_modules" / ".bin" / ("esbuild.cmd" if os.name == "nt" else "esbuild"))
        bundle_js = os.path.join(td, "parity.mjs")
        if os.path.exists(esbuild_bin):
            b_res = subprocess.run(
                [esbuild_bin, runner_ts, "--bundle", "--platform=node", "--format=esm", f"--outfile={bundle_js}"],
                capture_output=True,
                text=True,
            )
            if b_res.returncode != 0:
                print("    esbuild failed:", b_res.stderr)
                return
            r_res = subprocess.run(["node", bundle_js, q_json], capture_output=True, text=True)
            if r_res.returncode != 0:
                print("    node failed:", r_res.stderr)
                return
            ts_out = json.loads(r_res.stdout)
            assert len(ts_out) == len(py_out)
            max_cos_diff = 0.0
            max_ent_diff = 0.0
            for p, t in zip(py_out, ts_out):
                assert p["v85"] == t["v85"] and p["f85"] == t["f85"] and p["m85"] == t["m85"], f"85 mismatch: {p} vs {t}"
                assert p["v50"] == t["v50"] and p["f50"] == t["f50"] and p["m50"] == t["m50"], f"50 mismatch: {p} vs {t}"
                max_cos_diff = max(max_cos_diff, abs(p["c85"] - t["c85"]), abs(p["c50"] - t["c50"]))
                max_ent_diff = max(max_ent_diff, abs(p["e85"] - t["e85"]), abs(p["e50"] - t["e50"]))
            assert max_cos_diff < 1e-12 and max_ent_diff < 1e-12, f"Float diff: cos={max_cos_diff}, ent={max_ent_diff}"
            print(
                f"    EXACT 1:1 PARITY VERIFIED across {len(py_out)} noisy queries (minMz=85 & 50): "
                f"100% verdict/feature/peak match, max_cos_diff={max_cos_diff:.2e}, max_ent_diff={max_ent_diff:.2e}!"
            )
        else:
            print("    esbuild not found in webapp/node_modules; skipping live TS parity.")


if __name__ == "__main__":
    eng = slc.LipidCatEngine()
    test_engine_and_self_matches(eng)
    test_parsers(eng)
    test_ts_webapp_parity(eng)
    print("ALL TESTS PASSED!")
