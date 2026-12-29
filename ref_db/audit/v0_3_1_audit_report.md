# LipidCAT Reference Database — Independent Audit Report (`v0.3.1`)

- **Release Audited:** `v0.3.1` (`ref_db/`) — Option 1 Corning Glass Curation Patch over `v0.3.0` (4 containers: **Eppendorf + Fisherbrand + Axygen + Corning Glass**)
- **Baseline Releases:** `v0.3.0`, `v0.2.0`, and `v0.1.3`
- **Audit Script:** `ref_db/audit/audit_v0_3_1.py` (repo-relative, independent of `build_v0_3_1.py` / `self_audit_v0_3_1.py`)
- **Machine-Readable Outputs:** `ref_db/audit/v0_3_1_audit_results.json`, `ref_db/audit/v0_3_1_lopo_benchmark.csv`
- **Audit Verdict:** **`ALL_PASS`** (`0` blocking issues; runtime `56.5 s`)
- **Honest Corning Glass Framing:** Corning Glass is explicitly positioned as a **Legacy 2023 Single-Platform Bruker CSV Reference (`Grade C/D` only, `0` spectra in `Core_AHigh`)** with `15/15` spotless Corning `B3` spectra in `Extended` (`0.146%` of `Extended`), `21` Orbitrap-confirmed cross-container features (`<=4.54 ppm`, `<=0.259 min`), `2` quarantined published DBP ringing ghosts (`G0044`/`G0046`), and transparent documentation of the Canez & Li (2024) `Table S12` `+10 mDa` digit typo on `G0013` (`317.1262` vs `MSMS_Plan.xlsx` `317.1162` = `DBP [M+K]+`).
- **Zero-Commercial-Redistribution Policy:** `100%` of spectra in `ref_db/` (`11,125` empty-container leachable spectra + `414` authentic standard spectra) are empirically acquired on our 4 lab instruments (`Bruker_maXisII`, `Agilent_6546_QTOF`, `Thermo_QExactive_HF`, `Thermo_Exploris240`). `0` NIST or commercial spectra are redistributed; `GNPS_NIST14_READONLY` appears strictly as read-only annotation provenance metadata.

---

## 1. 8-Table Parity, Relational Integrity & `v0.3.1` Schema

SQLite (`lipid_cat_v0.3.1.sqlite`, `30.26 MB`), Parquet (`tables/*.parquet`), and CSV (`tables/*.csv`) match identically across all **8** tables (`PRAGMA foreign_key_check = 0`, `PRAGMA integrity_check = ok`). All `1,572 / 1,572` `v0.1.3` `LCAT_E_*` feature IDs, `1,048 / 1,048` `LCAT_E_CMP_*`, `2,626 / 2,626` `LCAT_E_SPEC_*`, `11,975 / 11,975` `v0.2.0` feature IDs, and `11,976 / 11,976` `v0.3.0` feature IDs are preserved with **`0` drift**, plus `1` clean Corning decoupling (`LCAT_MC_POS_0018_CORN` for `G0026` Palmitone `[M+NH4]+` -> `11,977` total features).

| Table / Export | Verified Count | Breakdown |
|---|---:|---|
| `compounds` | **10,840** | `Grade A=1,309 | B=2,964 | C=1,804 | D=4,763` (`31` cols; `+1` decoupled `LCAT_MC_CMP_0004_CORN` `C31H62O` Palmitone) |
| `features` | **11,977** | `11,673 Pos + 304 Neg`; **`6,578`** Primary MS2 + **`5,399`** Candidate MS1 (`46` cols) |
| `primary_ms2_features` | **6,578** | `6,460 Pos + 118 Neg`; **`4,627` Core** (`A=1,375` + `B=3,252`) + **`1,951` Extended** (`C=1,951`); `6,077` compounds (`-4` demoted Corning junk-`B3` features) |
| `ms1_candidate_pool` | **5,399** | `Grade D` lean pool (`5,278 MS1_Only + 121 C_LowSignal_Only`; `6,578 + 5,399 == 11,977`) |
| `spectra` | **11,125** | `7,672 A_High`, `159 B1`, `323 B2`, `364 B3_2023CSV (-5)`, `157 B4_OffRT`, `1,621 B5_SinglePlat_Gt1000Da`, `829 C_LowSignal (+5)` (`0` duplicate keys) |
| `quarantine_artifacts` | **16** | `13` Bruker Q-TOF ringing ghosts (`11` Eppendorf + `2` Corning `G0044`/`G0046`) + `3` SPLASH TG(d7); `0` solvent rows |
| `feature_container_evidence` | **13,535** | Normalized per-container provenance (`1,395` cross-container features; `711` cross-container Primary MS2) |
| `level1_authentic_standards` | **414** | Clean multi-CE (`CID20=140 / CID40=140 / CID60=134`) authentic standard reference (`327` Agilent + `87` Bruker; `PPG=258`, `PDMS=87`, `Triton=69`; strictly separated from empty-container leachables) |
| `Pos_Core_AHigh.{msp,mgf}` | **6,970** | Purity-verified, non-conflicting `A_High` spectra (`VERSION=v0.3.1`, `SCHYMANSKI_LEVEL`, `ELUTION_PROFILE`, `,`-escaped `CONTAINERS=`; **`0` Corning**) |
| `Neg_Core_AHigh.{msp,mgf}` | **213** | **`7,183`** Core total (`0` Corning) |
| `Pos_Extended.{msp,mgf}` | **9,895** | `A_High` + `B1`–`B5` + flagged conflicts (`-5` demoted junk Corning `B3`; `8` spotless Pos Corning `B3`) |
| `Neg_Extended.{msp,mgf}` | **401** | **`10,296`** Extended total (`7` spotless Neg Corning `B3`; **`15` Corning `B3` total = `0.146%`**) |
| `Level1_Authentic_Standards.{msp,mgf}` | **414** | Supplementary Level 1 standards (`LIBRARY_ROLE=LEVEL1_AUTHENTIC_STANDARDS_SUPPLEMENTARY`, `SCHYMANSKI_LEVEL=Level_1`) |
| `Quarantine_RingingArtifacts.msp` | **25** | Bruker Q-TOF ringing diagnostics (`0` leaks in `Core`/`Extended`) |

### Schymanski Level 1–5 Annotation Coverage (`v0.3.1`)

| Confidence Level | Compounds (`10,840`) | All Features (`11,977`) | Primary MS2 (`6,578`) | Cross-Container Primary (`711`) |
|---|---:|---:|---:|---:|
| **`Level_1`** (Authentic Standard MS2 + RT) | **11** | **13** | **13** | **6** |
| **`Level_2a`** (Probable Structure, Open/Ref MS2 Library) | **119** | **299** | **221** | **87** |
| **`Level_2b`** (Diagnostic Evidence / Series / Isomer) | **182** | **264** | **210** | **62** |
| **`Level_3`** (Tentative Candidate / Chemical Class / Hub) | **1,378** | **1,621** | **1,358** | **351** |
| **`Level_4`** (Unequivocal Molecular Formula) | **359** | **436** | **391** | **157** |
| **`Level_5`** (Exact Mass of Interest) | 8,789 | 9,342 | 4,383 | 48 |
| **`Unannotated_Paper_Discrepancy`** (Policy D1 Disproof) | 2 | 2 | 2 | 0 |
| **Annotated Total (`Level 1–4`)** | **2,049 (18.9%)** | **2,633 (22.0%)** | **2,193 (33.3%)** | **663 / 711 (93.3%)** |

- **Additional Annotation Metadata:** `132` compounds carry RDKit-validated SMILES/InChIKey; `1,975` compounds carry exact-mass-verified formulas (`+8` curated Corning ketone/dibenzoate/TG-adduct formulas; `0` empty formulas across `Level_1`, `Level_2a`, `Level_2b`, and `Level_4`); `670` Primary MS2 features carry `SIRIUS 6.6.4 / CANOPUS` chemical class annotations (`sirius_canopus_class`; `0` `"Spingolipids"` typos); `1,444` features (`1,028` Primary MS2) are tagged `elution_profile = continuous_bleed` vs `10,533` (`5,550` Primary MS2) `chromatographic_peak` (Policy A4); **`105`** strictly RT-monotonic `>=3`-member homologue chains (`358` compounds, adding Corning `C31/C33/C35` dialkyl ketone chain `KMD_C2H4_POS_220`).

### Per-Container Feature Breakdown

| Container | Features Total | Primary MS2 (`A+B+C`) | Grade `A` | Grade `B` | Grade `C` | Grade `D` | Unique / Cross | Primary MS2 `L1–L4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Eppendorf** | 1,572 | **679** | 217 | 290 | 172 | 893 | 1,079 / 493 | **455 (67.0%)** |
| **Fisherbrand** | 8,627 | **5,098** | 1,055 | 2,453 | 1,590 | 3,529 | 7,354 / 1,273 | **1,724 (33.8%)** |
| **Axygen** | 3,281 | **1,595** | 334 | 912 | 349 | 1,686 | 2,115 / 1,166 | **752 (47.1%)** |
| **Corning Glass** *(Legacy 2023 CSV)* | 55 | **20** | 2* | 6* | 12 | 35 | 34 / 21 | **20 (100.0%)** |

*\*`0` Corning 2023 CSV spectra are in `Core_AHigh`; the `2` Grade A and `6` Grade B Corning features are cross-container features whose `Core_AHigh` spectra come from Eppendorf/Fisher/Axygen Orbitrap or 2024 Q-TOF acquisitions.*

### 4-Tier `recommended_action` & Strict Policy A2 Verification

| `endogenous_analogue_status` | `recommended_action` | Compounds | Features | Spectra | `v0.3.1` Verification Highlights |
|---|---|---:|---:|---:|---|
| `CONFIRMED_ENDOGENOUS_MIMIC` | `WARN_QUANT_INTERFERENCE` | **72** | **190** | **547** | `+2` newly protected Corning `TG 52:0` amine adducts (`G0043` `[M+TEA+H]+` `-1.62 ppm` & `G0045` `[M+C5H13N+H]+` `+0.61 ppm`, `Level_2b`) atop `v0.3.0`'s `70` mimics |
| `CONFIRMED_EXOGENOUS` | `EXCLUDE_CONFIRMED_EXOGENOUS` | **80** | **152** | **399** | **Policy A2 100% PASS:** `+59` vs `v0.2.0` (`11` `Level_1` + `48` `Level_2a`), **`+0` vs `v0.3.0`**, **`0` `Level_2b–5` leaks** |
| `SOLVENT_BACKGROUND` | `EXCLUDE_SOLVENT_BACKGROUND` | **42** | **51** | **42** | Paper SI1 Tables S1–S3 overlaps retained transparently (`0` in `quarantine_artifacts`) |
| `UNANNOTATED_LEACHABLE` | `EXCLUDE_UNANNOTATED_LEACHABLE` | **10,646** | **11,584** | **10,137** | Reproducible empty-container leachables; all curated Corning `Level_2b/3` dialkyl ketones & glycol dibenzoates remain safely here per Policy A2 |

---

## 2. `v0.3.1` Option 1 Corning Glass Curation Patch & Zero-Defect Verification

- **All 7 Surgical Corning Fixes Verified (`audit_v0_3_1.py` Section `3L`: `0` issues):**
  1. **Demoted all `5` noise-corrupted / chimeric Corning `B3` spectra to `C_LowSignal`** (`LCAT_MC_SPEC_00006` `G0003` CID60 100% noise, `00014` `G0009` CID60 noise with `cos85=0.189` conflict, `00023` `G0012` CID60 100% noise, `00036` `G0021` CID20 impossible-MD noise, `00008` `G0007` CID20 chimeric `204.160`). **`15 / 15` remaining Corning `B3` spectra (`8 Pos + 7 Neg`)** in `Extended` pass all cleanliness & cross-platform agreement (`cos85 >= 0.95` on shared features) gates; `LCAT_MC_POS_0001/0003/0006/0012` cleanly demote to `Grade D` (`C_LowSignal_Only`); `LCAT_E_POS_0637` (`G0009`) remains `Grade A`.
  2. **Decoupled `G0026`/`G0011` (`C31H62O` Palmitone) from Fisher `LCAT_MC_POS_0018` (`C31H65NO` oxy-alkylamine):** `LCAT_MC_POS_0018` stays strictly Fisher-only (`Grade A`, `LCAT_MC_CMP_0004`, `continuous_bleed`), while `G0026` (`LCAT_MC_POS_0018_CORN`, `468.51430 [M+NH4]+`) and `G0011` (`LCAT_MC_POS_0005`, `451.48760 [M+H]+`) form `LCAT_MC_CMP_0004_CORN` (`C31H62O`, `Level_3`, `UNANN`).
  3. **Protected `G0043` (`LCAT_MC_POS_0029`, `TG 52:0 [M+TEA+H]+`) & `G0045` (`LCAT_MC_POS_0030`, `TG 52:0 [M+C5H13N+H]+`)** as `Level_2b` `WARN_QUANT_INTERFERENCE` (`CONFIRMED_ENDOGENOUS_MIMIC`, `is_endogenous_lipid_mimic=1`).
  4. **Curated Corning chemical families under strict Policy A2 (`UNANN`, all adducts `<4.2 ppm`):** `C31/C33/C35` dialkyl ketone homologue triad (`KMD_C2H4_POS_220`, strictly RT-monotonic `19.04 -> 19.88 -> 20.59m`: `C31H62O` Palmitone `Level_3`, `C33H66O` Di-n-hexadecyl ketone `Level_2b` with clean `B3` `-NH3 -> 479.5180` on `G0015`, `C35H70O` Stearone `Level_3`) and glycol dibenzoate plasticizers (`LCAT_MC_CMP_0012` `C18H18O5` DEGDB `G0033`/`G0025`, `LCAT_MC_CMP_0014` & `LCAT_E_CMP_0282` `C20H22O5` DPGDB `G0030`/`G0004`/`G0005`, `Level_3`).
  5. **Transparent Paper Typo Documentation (`G0013` / `LCAT_MC_POS_0007`):** Retained at `Level_5 UNANN` with explicit `annotation_rationale` documenting Canez & Li (2024) `Table S12` `+10 mDa` digit transcription typo (`317.1262` vs `MSMS_Plan.xlsx` `317.1162` = `DBP [M+K]+ +3.9 ppm`).
  6. **Orbitrap Re-Anchoring (`6` shared features):** Re-anchored `LCAT_MC_POS_0001/0008/0010/0011/0018/0020` `canonical_mz` (`-3.77..+1.63 ppm`) onto Fisher/Axygen Orbitrap with `spectra.precursor_mz`, `prec_offset_ppm`, and `compounds.rep_mz` synced.
- **All `v0.1.3` / `v0.2.0` / `v0.3.0` Zero-Defect Guarantees Preserved:** `312/312` `Level_1`/`Level_2a` curated adducts `<10 ppm` (max `7.16 ppm`), `0` `Level 1–4` formula-adduct contradictions, `0` RDKit SMILES/InChIKey/formula errors, `0` conflicted primary representatives, `0` Exploris `RF226 [226.50–226.92]`, `0` QE HF `305.090–305.130` in Core, `0` `<20 mDa` splits, `0` `>prec+2.0 Da`, `0` SPLASH/ghost leaks, `0` unmerged non-isomer duplicates (`111` MS2-divergent isomer pairs + `1` verified distinct-formula isobaric pair `C31H65NO` vs `C31H62O`).
- **3-Way Parser Round-Trip (`matchms` MSP + `matchms` MGF + `pyteomics` MGF):** **`0` defects across all `17,918` exported spectra** (`Pos_Core_AHigh=6,970`, `Neg_Core_AHigh=213`, `Pos_Extended=9,895`, `Neg_Extended=401`, `Level1_Authentic_Standards=414`, `Quarantine=25`) — `0` raw `NaN`/`None` literals, `0` demoted junk spectra in `Extended`, `0` RT unit mismatches (`<0.2 s`), full `v0.3.1` metadata parity (`VERSION=v0.3.1`).

---

## 3. Un-Leaked Leave-One-Platform-Out (LOPO) Benchmark (`v0.3.1` `Core_AHigh`)

All queries strictly use **raw `obs_prec_mz`** and **per-spectrum `dionex_rt_min`** (`±10 ppm` & `±0.30 min` plus RT-free `±10 ppm`; `2,881` total queries across all 4 containers; identical to `v0.3.0` because `0` Corning spectra enter `Core_AHigh`).

### 3A. Overall 4-Container LOPO (`ALL_4_CONTAINERS`)

| Held-Out Platform | Pol | `n` | Missed (`cand=0`) | `cand>=2` | Top-1 (Any) | `>=85 Da` `Cos>=0.70` (Med) | `>=50 Da` `Cos>=0.50` / `>=0.70` (Med) | RT-Free `>=50 Da` `Cos>=0.70` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Agilent 6546 Q-TOF | Pos | 96 | 1 | 2 | 99.0% | 83.3% (0.941) | 89.6% / 77.1% (0.887) | 74.0% |
| Bruker maXis II | Pos | 113 | 3 | 4 | 97.3% | 80.5% (0.883) | 85.0% / 75.2% (0.855) | 75.2% |
| Thermo Exploris 240 | Pos | 1,247 | 194 | 73 | 79.0% | 56.5% (0.876) | **78.2% / 64.2%** (0.901) | 56.1% |
| Thermo QE HF | Pos | 1,308 | 233 | 94 | 78.8% | 56.0% (0.881) | **77.1% / 63.3%** (0.895) | 55.0% |
| Agilent 6546 Q-TOF | Neg | 32 | 1 | 0 | 96.9% | 90.6% (0.975) | 96.9% / 90.6% (0.974) | 93.8% |
| Bruker maXis II | Neg | 31 | 0 | 0 | 100.0% | 87.1% (0.969) | 93.5% / 87.1% (0.969) | 87.1% |
| Thermo Exploris 240 | Neg | 29 | 0 | 0 | 100.0% | 93.1% (0.972) | 96.6% / 93.1% (0.957) | 96.6% |
| Thermo QE HF | Neg | 25 | 1 | 0 | 96.0% | 80.0% (0.953) | 88.0% / 80.0% (0.953) | 76.0% |
| **Pooled (`ALL_4`)** | **All** | **2,881** | **433** | **173** | **81.1%** | **59.4%** | **65.6%** (`>=0.70`) | **58.3%** |

### 3B. Per-Container LOPO Highlights (`v0_3_1_lopo_benchmark.csv`)

- **Eppendorf (4 platforms, Pos+Neg, `n = 533`)**: Agilent Pos `83.3%` (`0.941`), Bruker Pos `82.5%` (`0.894`), Exploris Pos `74.2%` (`0.932`, `>=50 Da` `78.7%` [`0.952`]), QE HF Pos `84.3%` (`0.942`); Neg `79.2–93.1%` (`0.940–0.981`).
- **Fisherbrand (Pos, 2-Orbitrap dominant)**: Exploris (`n=1,027`) med `cos50 = 0.914` (`>=0.50`: `78.3%`, `>=0.70`: `66.7%`); QE HF (`n=1,045`) med `cos50 = 0.910` (`>=0.50`: `76.5%`, `>=0.70`: `65.1%`).
- **Axygen (Pos, QE HF `sHCD20` vs Exploris `sHCD30-50`)**: Exploris (`n=320`) med `cos85 = 0.881` (`>=50 Da Cos>=0.50`: `79.4%`); QE HF (`n=330`) med `cos85 = 0.880` (`>=50 Da Cos>=0.50`: `77.3%`).

---

## 4. External 13,124-Spectrum Open-License Biological Lipid Decoy Benchmark

Tested against all `7,183` `v0.3.1` `Core_AHigh` spectra under **worst-case RT-free (cross-column)** matching (`Cos >= 0.70`) using our `13,124`-spectrum open-license experimental HRMS lipid benchmark (`MassBank_2026.11`, `GNPS_BILELIB19`, `GNPS_LIBRARY`, `RIKEN_OxPLs`, `GNPS_BERKELEY_LAB`; `12,227` strict non-mimic + `897` mimic-class).

| Polarity & Window | Strict Non-Mimic | Isobaric Cands (`uniq IK14`) | FP vs `CONFIRMED_EXOG` | FP vs `SOLVENT_BG` | FP vs `UNANNOTATED` (`>=85` / `>=50`) | Overall FPR (`>=85` / `>=50`) | Isobaric FPR (`>=85` / `>=50`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Pos `±10 ppm`** | 7,326 | 790 (`186`) | **0 (0.000%)** | **0 (0.000%)** | **4** (`3` IK14) / **3** (`2` IK14) | **0.055% / 0.041%** | **0.51% / 0.38%** |
| **Pos `±20 ppm`** | 7,326 | 1,214 (`282`) | **0 (0.000%)** | **0 (0.000%)** | **4** (`3` IK14) / **3** (`2` IK14) | **0.055% / 0.041%** | **0.33% / 0.25%** |
| **Neg `±10 ppm`** | 4,901 | 11 (`3`) | **0 (0.000%)** | **0 (0.000%)** | **0 / 0** | **0.000% / 0.000%** | **0.00% / 0.00%** |
| **Neg `±20 ppm`** | 4,901 | 16 (`6`) | **0 (0.000%)** | **0 (0.000%)** | **0 / 0** | **0.000% / 0.000%** | **0.00% / 0.00%** |

- **`0 / 12,227` (`0.000%` FPR)** against BOTH `EXCLUDE_CONFIRMED_EXOGENOUS` (`80` compounds) and `EXCLUDE_SOLVENT_BACKGROUND` (`42` compounds) across both polarities and windows!
- **`0` biological TGs, DGs, MGs, PCs, PEs, SMs, Bile Acids, or Estradiol isomers** falsely hit `EXCLUDE_*`. All `4` remaining Pos hits (`3` Fisher-only `Level_3` features: `LCAT_MC_POS_1386`, `LCAT_MC_POS_2193`, `LCAT_MC_POS_1364`) are unchanged from `v0.3.0`.
- **External Endogenous-Mimic Validation (`WARN_QUANT_INTERFERENCE`):** Pos `28 / 59` (`±10 ppm`) / `29 / 65` (`±20 ppm`) and Neg `5 / 17` (`±10 ppm`) / `5 / 20` (`±20 ppm`) correctly triggered `WARN_QUANT_INTERFERENCE`.
