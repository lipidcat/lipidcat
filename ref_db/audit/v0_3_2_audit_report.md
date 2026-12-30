# LipidCAT Reference Database — Independent Audit Report (`v0.3.2`)

- **Release Audited:** `v0.3.2` (`ref_db/`) — Curation Patch over `v0.3.1` (**Chromatographic Tail Consolidation**, **High-Cosine In-DB `Level_2b` Annotation Propagation**, and **False Low-CE vs High-CE MS2 Conflict Cleanup**; 4 containers: **Eppendorf + Fisherbrand + Axygen + Corning Glass**)
- **Baseline Releases:** `v0.3.1`, `v0.3.0`, `v0.2.0`, and `v0.1.3`
- **Audit Script:** `ref_db/audit/audit_v0_3_2.py` (repo-relative, independent of `build_v0_3_2.py` / `self_audit_v0_3_2.py`; degrades gracefully on public clones without local snapshots or decoy files)
- **Machine-Readable Outputs:** `ref_db/audit/v0_3_2_audit_results.json`, `ref_db/audit/v0_3_2_lopo_benchmark.csv`, `ref_db/audit/v0_3_2_tail_consolidation.csv`
- **Audit Verdict:** **`ALL_PASS`** (`0` blocking issues; runtime `63.18 s`)
- **Honest Corning Glass Framing:** Preserved 100% from `v0.3.1` — **Legacy 2023 Single-Platform Bruker CSV Reference (`Grade C/D` only, `0` spectra in `Core_AHigh`)** with `15/15` spotless Corning `B3` spectra in `Extended` (`0.146%` of `Extended`), `21` Orbitrap-confirmed cross-container features (`<=4.54 ppm`, `<=0.259 min`), `2` quarantined published DBP ringing ghosts (`G0044`/`G0046`), and transparent documentation of the Canez & Li (2024) `Table S12` `+10 mDa` digit typo on `G0013` (`317.1262` vs `317.1162` = `DBP [M+K]+`).
- **Zero-Commercial-Redistribution Policy:** `100%` of spectra in `ref_db/` (`11,092` empty-container leachable spectra + `414` authentic standard spectra) are empirically acquired on our 4 lab instruments (`Bruker_maXisII`, `Agilent_6546_QTOF`, `Thermo_QExactive_HF`, `Thermo_Exploris240`). `0` NIST or commercial spectra are redistributed; `GNPS_NIST14_READONLY` appears strictly as read-only annotation provenance metadata.

---

## 1. 8-Table Parity, Relational Integrity & `v0.3.2` Schema

SQLite (`lipid_cat_v0.3.2.sqlite`, `30.19 MB`), Parquet (`tables/*.parquet`), and CSV (`tables/*.csv`) match identically across all **8** tables (`PRAGMA foreign_key_check = 0`, `PRAGMA integrity_check = ok`). All `1,572 / 1,572` `v0.1.3` `LCAT_E_*` feature IDs, `1,048 / 1,048` `LCAT_E_CMP_*`, `2,626 / 2,626` `LCAT_E_SPEC_*`, `309 / 309` `in_original_paper == 1` features, and `55 / 55` Corning features are preserved with **`0` drift**. Exactly **`23`** verified monotonic post-peak chromatographic tail features (`23` singleton `LCAT_MC_*` compounds, `33` spectra, `23` evidence rows) were retired cleanly from `v0.3.1` (`11,977 - 23 = 11,954` features, `0` added).

| Table / Export | Verified Count | Breakdown |
|---|---:|---|
| `compounds` | **10,817** | `Grade A=1,307 | B=2,950 | C=1,797 | D=4,763` (`31` cols; `-23` retired singleton tail compounds) |
| `features` | **11,954** | `11,650 Pos + 304 Neg`; **`6,555`** Primary MS2 + **`5,399`** Candidate MS1 (`46` cols; `-23` retired tails) |
| `primary_ms2_features` | **6,555** | `6,437 Pos + 118 Neg`; **`4,611` Core** (`A=1,373` + `B=3,238`) + **`1,944` Extended** (`C=1,944`); `6,054` compounds |
| `ms1_candidate_pool` | **5,399** | `Grade D` lean pool (`5,278 MS1_Only + 121 C_LowSignal_Only`; `6,555 + 5,399 == 11,954`) |
| `spectra` | **11,092** | `7,644 A_High`, `159 B1`, `323 B2`, `364 B3_2023CSV`, `156 B4_OffRT`, `1,617 B5_SinglePlat_Gt1000Da`, `829 C_LowSignal` (`-33` retired tail spectra; `0` duplicate keys) |
| `quarantine_artifacts` | **16** | `13` Bruker Q-TOF ringing ghosts (`11` Eppendorf + `2` Corning `G0044`/`G0046`) + `3` SPLASH TG(d7); `0` solvent rows |
| `feature_container_evidence` | **13,512** | Normalized per-container provenance (`1,395` cross-container features; `711` cross-container Primary MS2; `13,512/13,512` `has_ms2`/`best_ms2_grade_in_container` 100% consistent with `spectra`) |
| `level1_authentic_standards` | **414** | Clean multi-CE (`CID20=140 / CID40=140 / CID60=134`) authentic standard reference (`327` Agilent + `87` Bruker; `PPG=258`, `PDMS=87`, `Triton=69`; strictly separated from empty-container leachables) |
| `Pos_Core_AHigh.{msp,mgf}` | **7,027** | Purity-verified, non-conflicting `A_High` spectra (`VERSION=v0.3.2`, `+57` net vs `v0.3.1` from `+80` false-conflict restorations minus `-23` retired tail `A_High` spectra; **`0` Corning**) |
| `Neg_Core_AHigh.{msp,mgf}` | **213** | **`7,240`** Core total (`0` Corning; `0` unflagged `cross_plat_ms2_max_cos < 0.30`) |
| `Pos_Extended.{msp,mgf}` | **9,862** | `A_High` + `B1`–`B5` + flagged conflicts (`-33` retired tail spectra; `8` spotless Pos Corning `B3`) |
| `Neg_Extended.{msp,mgf}` | **401** | **`10,263`** Extended total (`7` spotless Neg Corning `B3`; **`15` Corning `B3` total = `0.146%`**) |
| `Level1_Authentic_Standards.{msp,mgf}` | **414** | Supplementary Level 1 standards (`LIBRARY_ROLE=LEVEL1_AUTHENTIC_STANDARDS_SUPPLEMENTARY`, `SCHYMANSKI_LEVEL=Level_1`) |
| `Quarantine_RingingArtifacts.msp` | **25** | Bruker Q-TOF ringing diagnostics (`0` leaks in `Core`/`Extended`) |

### Schymanski Level 1–5 Annotation Coverage (`v0.3.2`)

| Confidence Level | Compounds (`10,817`) | All Features (`11,954`) | Primary MS2 (`6,555`) | Cross-Container Primary (`711`) |
|---|---:|---:|---:|---:|
| **`Level_1`** (Authentic Standard MS2 + RT) | **11** | **13** | **13** | **6** |
| **`Level_2a`** (Probable Structure, Open/Ref MS2 Library) | **119** | **299** | **221** | **87** |
| **`Level_2b`** (Diagnostic Evidence / Series / Isomer / In-DB Propagation) | **204** | **287** | **233** | **62** |
| **`Level_3`** (Tentative Candidate / Chemical Class / Hub) | **1,376** | **1,619** | **1,356** | **351** |
| **`Level_4`** (Unequivocal Molecular Formula) | **358** | **435** | **390** | **157** |
| **`Level_5`** (Exact Mass of Interest) | 8,747 | 9,299 | 4,340 | 48 |
| **`Unannotated_Paper_Discrepancy`** (Policy D1 Disproof) | 2 | 2 | 2 | 0 |
| **Annotated Total (`Level 1–4`)** | **2,068 (19.1%)** | **2,653 (22.2%)** | **2,213 (33.8%)** | **663 / 711 (93.3%)** |

- **Additional Annotation Metadata:** `131` compounds carry RDKit-validated SMILES/InChIKey; `1,995` compounds carry exact-mass-verified formulas (`+20` net vs `v0.3.1` from `+23` propagated `Level_2b` formulas minus `-3` retired tails; `0` empty formulas across `Level_1`, `Level_2a`, `Level_2b`, and `Level_4`); `669` Primary MS2 features carry `SIRIUS 6.6.4 / CANOPUS` chemical class annotations (`sirius_canopus_class`; `0` `"Spingolipids"` typos); `1,444` features (`1,028` Primary MS2) are tagged `elution_profile = continuous_bleed` vs `10,510` (`5,527` Primary MS2) `chromatographic_peak` (Policy A4); **`105`** strictly RT-monotonic `>=3`-member homologue chains (`358` compounds).

### Per-Container Feature Breakdown

| Container | Features Total | Primary MS2 (`A+B+C`) | Grade `A` | Grade `B` | Grade `C` | Grade `D` | Unique / Cross | Primary MS2 `L1–L4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Eppendorf** | 1,572 | **679** | 217 | 290 | 172 | 893 | 1,079 / 493 | **455 (67.0%)** |
| **Fisherbrand** | 8,610 | **5,081** | 1,055 | 2,442 | 1,584 | 3,529 | 7,337 / 1,273 | **1,745 (34.3%)** |
| **Axygen** | 3,275 | **1,589** | 333 | 908 | 348 | 1,686 | 2,109 / 1,166 | **751 (47.3%)** |
| **Corning Glass** *(Legacy 2023 CSV)* | 55 | **20** | 2* | 6* | 12 | 35 | 34 / 21 | **20 (100.0%)** |

*\*`0` Corning 2023 CSV spectra are in `Core_AHigh`; the `2` Grade A and `6` Grade B Corning features are cross-container features whose `Core_AHigh` spectra come from Eppendorf/Fisher/Axygen Orbitrap or 2024 Q-TOF acquisitions.*

### 4-Tier `recommended_action` & Strict Policy A2 Verification

| `endogenous_analogue_status` | `recommended_action` | Compounds | Features | Spectra | `v0.3.2` Verification Highlights |
|---|---|---:|---:|---:|---|
| `CONFIRMED_ENDOGENOUS_MIMIC` | `WARN_QUANT_INTERFERENCE` | **85** | **204** | **561** | **`+13` newly protected endogenous-mimic `Level_2b` compounds (`+14` features incl. co-eluting `C22H43NO` `[M-H2O+H]+` sibling `LCAT_MC_POS_1512` in `LCAT_MC_CMP_1439`)** atop `v0.3.1`'s `72` mimics |
| `CONFIRMED_EXOGENOUS` | `EXCLUDE_CONFIRMED_EXOGENOUS` | **80** | **152** | **399** | **Policy A2 100% PASS:** `+59` vs `v0.2.0` (`11` `Level_1` + `48` `Level_2a`), **`+0` vs `v0.3.0`**, **`+0/-0` vs `v0.3.1`**, **`0` `Level_2b–5` leaks** |
| `SOLVENT_BACKGROUND` | `EXCLUDE_SOLVENT_BACKGROUND` | **42** | **51** | **42** | Paper SI1 Tables S1–S3 overlaps retained transparently (`0` in `quarantine_artifacts`) |
| `UNANNOTATED_LEACHABLE` | `EXCLUDE_UNANNOTATED_LEACHABLE` | **10,610** | **11,547** | **10,090** | Reproducible empty-container leachables; all `10` exogenous `v0.3.2` propagated `Level_2b` compounds remain safely here per Policy A2 |

---

## 2. `v0.3.2` Curation Patch & Zero-Defect Verification

- **All 3 `v0.3.2` Curation Pillars Independently Verified (`audit_v0_3_2.py` Section `3M`: `0` issues):**
  1. **Chromatographic Tail Consolidation (`ref_db/audit/v0_3_2_tail_consolidation.csv`, `23` retired post-peak tails / `33` spectra):**
     - Verified every manifest row meets dual-evidence tail gates (`bp_ratio <= 0.35`, `ms1_height_ratio <= 0.35`, `0.30 < delta_rt_min <= 3.50 min`, `max_cos50 >= 0.90`, all `LCAT_MC_*`, `0` paper / `0` Corning / `0` `WARN` rows retired, all `23` parents intact).
     - Confirmed `0` retired feature/compound/spectrum IDs remain in `features`, `compounds`, `spectra`, `primary_ms2_features`, `feature_container_evidence`, or any `Core_AHigh`/`Extended` library — specifically `Irgafos 168` tails `LCAT_MC_POS_0956`/`2828` and `Ox-Irgafos 168 [2M+H]+` tails `5505`/`5506`/`5507` are absent, **`Example: Irgafos 168` (`647.4596 ±10 ppm`, Pos) returns ONLY `['LCAT_E_POS_0001']`** in `primary_ms2_features`, and `LCAT_MC_POS_0099` (Butylparaben isomer) remains protected.
  2. **High-Cosine In-DB `Level_2b` Annotation Propagation (`annotation_source == "InternalMS2Propagation"`, `23` compounds / `24` features):**
     - Verified all `23` promoted compounds (`15` Tier 1 from `Level_1`/`2a` + `8` Tier 2 from `Level_2b`, all `Level_5` in frozen `v0.3.1`, `0` unexpected level changes elsewhere) carry `schymanski_level = Level_2b`, empty `smiles` & `inchikey` per Policy A2, exact-mass-verified formulas, and all `24` propagated features have curated adducts **`<= 4.53 ppm`** vs theory (strict `<10 ppm`).
     - Verified **`13` endogenous lipid/fatty-amide mimic compounds (`14` features, including co-eluting `C22H43NO` `[M-H2O+H]+` sibling `LCAT_MC_POS_1512` synced inside `LCAT_MC_CMP_1439` with `LCAT_MC_POS_1442` `[M-NH3-H2O+H]+`)** are protected as `WARN_QUANT_INTERFERENCE`, while all **`10` exogenous `Level_2b` compounds** stay safely in `EXCLUDE_UNANNOTATED_LEACHABLE` (**`0` Policy A2 violations**).
  3. **False Low-CE vs High-CE MS2 Conflict Cleanup (`73` features / `80` spectra cleared):**
     - Verified exact `73` surviving features (`71` Tier A + `2` Tier B: `LCAT_MC_POS_0122` & `LCAT_MC_POS_0180`; `80` spectra) had false low-CE vs high-CE `ms2_conflict_flag` cleared (`0` new conflicts added; `231` conflicted features / `442` conflicted spectra remain; `0` conflicted primary representatives).
     - Verified **`LCAT_MC_POS_0180` (`C -> A`, restored to Core)** and **`LCAT_MC_POS_0122` (`B -> A`, Core)** both hold `Grade A`, `PRIMARY_MS2_CORE`, `n_spectra_core_AHigh == 2`.
     - **Adversarial Audit Remediation Verified:** Stale cross-CE `< 0.30` `cross_plat_ms2_max_cos` values on `52` unflagged low-CE spectra were cleared to `NaN` (preserving strict **`n_unflagged_lt03_core == 0`** and clean `Pos_Core_AHigh.{msp,mgf}` metadata), and all **`13,512 / 13,512`** `feature_container_evidence` rows (`has_ms2`, `best_ms2_grade_in_container`) match `spectra` 100% (`8` Tier A/B upgrades + `12` inherited `v0.3.0` rows synced).
- **All Inherited `v0.1.3` / `v0.2.0` / `v0.3.0` / `v0.3.1` Zero-Defect Guarantees Preserved:** `15/15` spotless Corning `B3` in `Extended` (`0` Corning in Core), `312/312` `Level_1`/`Level_2a` curated adducts `<10 ppm` (max `7.16 ppm`), `0` `Level 1–4` formula-adduct contradictions, `0` RDKit SMILES/InChIKey/formula errors, `0` Exploris `RF226 [226.50–226.92]`, `0` QE HF `305.090–305.130` in Core, `0` `<20 mDa` splits, `0` `>prec+2.0 Da`, `0` SPLASH/ghost leaks, `0` pairwise ~40 eV `2-vs-2` splits in Core, `0` unmerged non-isomer duplicates (`110` MS2-divergent isomer pairs + `1` distinct-formula isobaric pair `C31H65NO` vs `C31H62O`).
- **3-Way Parser Round-Trip (`matchms` MSP + `matchms` MGF + `pyteomics` MGF):** **`0` defects across all `17,942` exported spectra** (`Pos_Core_AHigh=7,027`, `Neg_Core_AHigh=213`, `Pos_Extended=9,862`, `Neg_Extended=401`, `Level1_Authentic_Standards=414`, `Quarantine=25`) — `0` raw `NaN`/`None` literals, `0` retired tail IDs or demoted junk spectra in any library, `0` RT unit mismatches (`<0.2 s`), full `v0.3.2` metadata parity (`VERSION=v0.3.2`).

---

## 3. Un-Leaked Leave-One-Platform-Out (LOPO) Benchmark (`v0.3.2` `Core_AHigh`)

All queries strictly use **raw `obs_prec_mz`** and **per-spectrum `dionex_rt_min`** (`±10 ppm` & `±0.30 min` plus RT-free `±10 ppm`; `2,879` total queries across all 4 containers).

### 3A. Overall 4-Container LOPO (`ALL_4_CONTAINERS`)

| Held-Out Platform | Pol | `n` | Missed (`cand=0`) | `cand>=2` | Top-1 (Any) | `>=85 Da` `Cos>=0.70` (Med) | `>=50 Da` `Cos>=0.50` / `>=0.70` (Med) | RT-Free `>=50 Da` `Cos>=0.70` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Agilent 6546 Q-TOF | Pos | 96 | 1 | 2 | 99.0% | 83.3% (0.941) | 89.6% / 77.1% (0.887) | 74.0% |
| Bruker maXis II | Pos | 115 | 3 | 4 | 97.4% | 79.1% (0.877) | 83.5% / 73.9% (0.855) | 73.9% |
| Thermo Exploris 240 | Pos | 1,245 | 195 | 73 | 78.8% | 56.5% (0.877) | **78.0% / 64.2%** (0.901) | 56.2% |
| Thermo QE HF | Pos | 1,306 | 235 | 93 | 78.6% | 56.0% (0.881) | **76.9% / 63.2%** (0.895) | 55.1% |
| Agilent 6546 Q-TOF | Neg | 32 | 1 | 0 | 96.9% | 90.6% (0.975) | 96.9% / 90.6% (0.974) | 93.8% |
| Bruker maXis II | Neg | 31 | 0 | 0 | 100.0% | 87.1% (0.969) | 93.5% / 87.1% (0.969) | 87.1% |
| Thermo Exploris 240 | Neg | 29 | 0 | 0 | 100.0% | 93.1% (0.972) | 96.6% / 93.1% (0.957) | 96.6% |
| Thermo QE HF | Neg | 25 | 1 | 0 | 96.0% | 80.0% (0.953) | 88.0% / 80.0% (0.953) | 76.0% |
| **Pooled (`ALL_4`)** | **All** | **2,879** | **436** | **172** | **80.9%** | **59.4%** | **65.5%** (`>=0.70`) | **58.3%** |

### 3B. Per-Container LOPO Highlights (`v0_3_2_lopo_benchmark.csv`)

- **Eppendorf (4 platforms, Pos+Neg, `n = 533`)**: Agilent Pos `83.3%` (`0.941`), Bruker Pos `82.5%` (`0.894`), Exploris Pos `74.2%` (`0.932`, `>=50 Da` `78.7%` [`0.952`]), QE HF Pos `84.3%` (`0.942`); Neg `79.2–93.1%` (`0.940–0.981`).
- **Fisherbrand (Pos, 2-Orbitrap dominant)**: Exploris (`n=1,027`) med `cos50 = 0.914` (`>=0.50`: `78.1%`, `>=0.70`: `66.5%`); QE HF (`n=1,045`) med `cos50 = 0.910` (`>=0.50`: `76.3%`, `>=0.70`: `64.9%`).
- **Axygen (Pos, QE HF `sHCD20` vs Exploris `sHCD30-50`)**: Exploris (`n=319`) med `cos85 = 0.882` (`>=50 Da Cos>=0.50`: `79.0%`); QE HF (`n=329`) med `cos85 = 0.881` (`>=50 Da Cos>=0.50`: `76.9%`).

---

## 4. External 13,124-Spectrum Open-License Biological Lipid Decoy Benchmark

Tested against all `7,240` `v0.3.2` `Core_AHigh` spectra under **worst-case RT-free (cross-column)** matching (`Cos >= 0.70`) using our `13,124`-spectrum open-license experimental HRMS lipid benchmark (`MassBank_2026.11`, `GNPS_BILELIB19`, `GNPS_LIBRARY`, `RIKEN_OxPLs`, `GNPS_BERKELEY_LAB`; `12,227` strict non-mimic + `897` mimic-class).

| Polarity & Window | Strict Non-Mimic | Isobaric Cands (`uniq IK14`) | FP vs `CONFIRMED_EXOG` | FP vs `SOLVENT_BG` | FP vs `UNANNOTATED` (`>=85` / `>=50`) | Overall FPR (`>=85` / `>=50`) | Isobaric FPR (`>=85` / `>=50`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Pos `±10 ppm`** | 7,326 | 790 (`186`) | **0 (0.000%)** | **0 (0.000%)** | **4** (`3` IK14) / **3** (`2` IK14) | **0.055% / 0.041%** | **0.51% / 0.38%** |
| **Pos `±20 ppm`** | 7,326 | 1,214 (`282`) | **0 (0.000%)** | **0 (0.000%)** | **4** (`3` IK14) / **3** (`2` IK14) | **0.055% / 0.041%** | **0.33% / 0.25%** |
| **Neg `±10 ppm`** | 4,901 | 11 (`3`) | **0 (0.000%)** | **0 (0.000%)** | **0 / 0** | **0.000% / 0.000%** | **0.00% / 0.00%** |
| **Neg `±20 ppm`** | 4,901 | 16 (`6`) | **0 (0.000%)** | **0 (0.000%)** | **0 / 0** | **0.000% / 0.000%** | **0.00% / 0.00%** |

- **`0 / 12,227` (`0.000%` FPR)** against BOTH `EXCLUDE_CONFIRMED_EXOGENOUS` (`80` compounds) and `EXCLUDE_SOLVENT_BACKGROUND` (`42` compounds) across both polarities and windows!
- **`0` biological TGs, DGs, MGs, PCs, PEs, SMs, Bile Acids, or Estradiol isomers** falsely hit `EXCLUDE_*`. All `4` remaining Pos hits (`3` Fisher-only `Level_3` features: `LCAT_MC_POS_1386`, `LCAT_MC_POS_2193`, `LCAT_MC_POS_1364`) are unchanged from `v0.3.0`/`v0.3.1` (`0` regressions from the `+57` net `Core_AHigh` spectra).
- **External Endogenous-Mimic Validation (`WARN_QUANT_INTERFERENCE`):** Pos `28 / 59` (`±10 ppm`) / `29 / 65` (`±20 ppm`) and Neg `5 / 17` (`±10 ppm`) / `5 / 20` (`±20 ppm`) correctly triggered `WARN_QUANT_INTERFERENCE`.
