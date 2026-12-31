# Container-Documented External Validation

RT-free Lipid CAT `v0.3.2` validation across **6 public LC-HRMS/MS datasets** (`159,603` MS2 scans, `21,226` aligned features, `2,226` MS2-linked published lipids; 3 repositories, 5 MS platforms, Pos + Neg).

## Summary

| Study (Repo) | Stated Container | Platform | MS2 Scans | Hits (Rem / Flg) | Pos `Eppendorf` (vs 8.8% DB) | Blank / Control Validation | Bio-Lipid Wrong `Remove` |
|---|---|---|---:|---:|---:|---|---:|
| **`ST004229`** (MW) | Corning PYREX glass + PTFE caps *(plastic plates/tips upstream)* | QE HF-X | 60,659 | 233 (216 / 17) | 54.4% (6.2×) | Blank 8.80% vs Sample 6.26% (**1.41×**); 165/233 shared | **0 / 1,011** |
| **`MTBLS291`** (MTBLS) | 4 mL glass vials (MTBE) | Bruker maXis | 2,950 | 0* | — | *+21.5 ppm drift; 0 PP leachables @ ±50 ppm | **0 / 2** |
| **`ST002283`** (MW) | Eppendorf LoBind + fresh Eppendorf PP | Orbitrap ID-X | 43,454 | 78 (71 / 7) | **72.7% (8.3×)** | AcquireX blank-excluded; 78 hits still in Sample+QC | **0 / 826** |
| **`MTBLS13880`** (MTBLS) | Eppendorf PP tubes | QE HF | 22,478 | 192 (177 / 15) | **38.7% (4.4×)** | `AB` 4.10% > Sample 3.98% > `Solvent1` 3.29% (**56** `AB`-only); caught `DG 24:3` = Irgafos 168 degradant | **0 / 387** |
| **`MSV000088283`** (GNPS) | Safe-Lock Eppendorf → glass vials | TripleTOF 6600 | 21,150 | 179 (148 / 31) | **64.6% (7.3×)** | Blank/Sample ≥ 0.5: Pos **3.8×**, Neg **3.6×**; live Web App **100% exact** (21,226 rows in 1.2 s) | — |
| **`MSV000084102`** (GNPS) | Thermo vial caps (`+` / `++` / `++++`) vs `no_cap` | QE Pos | 8,912 | 30 (30 / 0) | 37.0% (4.2×) | `no_cap` **0 PDMS** (2 `mp≥3`) → `++++` **5 PDMS + 3 Triton** (12, **6×**) | — |

## Files

- `datasets.json` — 6-study manifest with DOIs, download URLs, and verbatim container quotes
- `report.md` — full forensic audit, misannotation proofs, and post-audit curation fixes (`LCAT_MC_POS_1077`, `LCAT_E_POS_0084`, `LCAT_MC_POS_0788`)
- `results/summary.csv`, `results/live_webapp_verification.json`, `results/per_dataset/*_audit.{json,md}` — structured metrics & per-study audit outputs
- `scripts/` — `screen_lipidcat.py` (exact RT-free engine), `run_all_audits.py`, `verify_live_webapp.py`, `test_harness.py`

## Rules

- RT-free matching against `ref_db/web_bundle_v0.3.2.json.gz`: `±10 ppm`, `cosine ≥ 0.70`, `tol = 0.02 Da`, `m/z ≥ 85` primary (`≥ 50` & `mp ≥ 3` sensitivity).
- Endogenous mimics (`WARN_QUANT_INTERFERENCE`) always yield `Keep & flag`; MS1-only or already-named features never auto-remove.

## Usage

- **Unit tests:** `python case_study/container_validation/scripts/test_harness.py`
- **Re-run audits:** download study files listed in `datasets.json` into `case_study/container_validation/data/<STUDY_ID>/`, then run `python case_study/container_validation/scripts/run_all_audits.py`
