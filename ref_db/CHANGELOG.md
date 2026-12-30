# Changelog — LipidCAT Reference Database

All notable changes to the LipidCAT Reference Database (`ref_db/`) are documented in this file following [Semantic Versioning](https://semver.org/).

---

## [v0.3.2] — 2026-12-29
Targeted **Chromatographic Tail Consolidation, High-Cosine In-DB `Level_2b` Annotation Propagation & False Low-CE/High-CE Conflict Cleanup** patch built deterministically atop `v0.3.1` via `pipeline/build_db/build_v0_3_2.py` and verified **`ALL_PASS` (`0` issues)** by independent `ref_db/audit/audit_v0_3_2.py` (bundled with `web_bundle_v0.3.2.json.gz`, `2.61 MB`).

### Fixed & Curated
- **Retired `23` Verified Monotonic Post-Peak Chromatographic Tails (`ref_db/audit/v0_3_2_tail_consolidation.csv`):**
  - Applied strict dual-evidence tail retirement (`bp_ratio <= 0.35`, `ms1_height_ratio <= 0.35`, `0.30 < dRT <= 3.50 min`, `max_cos50 >= 0.90`, `chromatographic_peak`, all `LCAT_MC_*`, `0` paper / `0` Corning / `0` `WARN` rows), removing `23` singleton tail compounds, `23` features, `33` spectra, and `23` container-evidence rows.
  - Eliminated `Irgafos 168` post-peak tails (`LCAT_MC_POS_0956`, `LCAT_MC_POS_2828` -> `LCAT_E_POS_0001`), `Ox-Irgafos 168 [2M+H]+` tails (`LCAT_MC_POS_5505/5506/5507` -> `LCAT_E_POS_0284`), `Erucyl erucamide` tails (`2810/2813` -> `0954`), `Des-pivaloyl Irgaclear XT 386` tail (`0236` -> `0235`), and `15` additional overloaded Fisher/Axygen tails while preserving `LCAT_MC_POS_0099` (Butylparaben isomer). `Example: Irgafos 168` (`647.4596 ±10 ppm`) now returns strictly a single clean hit (`LCAT_E_POS_0001`).
- **In-DB High-Cosine `Level_2b` Annotation Propagation (`InternalMS2Propagation`):**
  - Propagated `23` surviving `Level_5` targets (`15` Tier 1 from `Level_1/2a` + `8` Tier 2 from `Level_2b`; `|dppm| <= 3.0 ppm`, `cos >= 0.90`, `>=1` high-CE spectrum) to `Level_2b` with empty SMILES/InChIKey and exact-mass-verified adducts (`<= 4.53 ppm` vs theory), plus synced co-eluting `C22H43NO` `[M-H2O+H]+` sibling `LCAT_MC_POS_1512` (`+0.38 ppm`) in `LCAT_MC_CMP_1439` (`23` compounds / `24` features total).
  - Protected **`13` newly propagated endogenous lipid / fatty-amide mimic compounds (`14` features)** under `WARN_QUANT_INTERFERENCE` (`85` compounds / `204` features total) and retained all **`10` exogenous `Level_2b` compounds** in `EXCLUDE_UNANNOTATED_LEACHABLE` (**`0` Policy A2 violations**).
- **Cleared `73` False Low-CE vs High-CE MS2 Conflicts (`80` Spectra) & Synced FCE Grades:**
  - Cleared `71` Tier A (`77` low-CE minority spectra) + `2` Tier B (`LCAT_MC_POS_0122`, `LCAT_MC_POS_0180`, `3` spectra) false cross-CE `ms2_conflict_flag` flags, restoring **`LCAT_MC_POS_0180` (`C -> A`, Core)** and **`LCAT_MC_POS_0122` (`B -> A`, Core)** (`231` conflicted features / `442` spectra remain; `0` conflicted primary representatives).
  - Cleared stale `< 0.30` cross-CE `cross_plat_ms2_max_cos` values on `52` unflagged low-CE spectra to `NaN` (`n_unflagged_lt03_core == 0`) and recomputed `feature_container_evidence` (`has_ms2`, `best_ms2_grade_in_container`) across all `13,512` rows (`8` Tier A/B upgrades + `12` stale inherited `v0.3.0` rows synced).
- **Upstream Pipeline Bug Fixes (`pipeline/build_db/build_v0_2_0.py`, `pipeline/annotations/run_tier3_formula_suspects_and_sirius_prep.py`):**
  - Hardened QE HF anchor selection & `(fid, inst, ce, cont)` deduplication, added CE-regime guarding (`CE20_SET`/`CE40_SET`) in Stage 4 connected-component conflict checks to prevent cross-CE false conflicts, and ranked non-conflicted primary representatives ahead of conflicted spectra in `best_purity_spec()`.

### Release Metrics (`v0.3.1` -> `v0.3.2`)
- `compounds`: `10,840` -> **`10,817`** (`A=1,307 / B=2,950 / C=1,797 / D=4,763`; `131` SMILES, `1,995` formulas; `105` homologue chains)
- `features`: `11,977` -> **`11,954`** (`11,650 Pos + 304 Neg`; `1,395` cross-container; `100%` `LCAT_E_*` [`1,572`], paper [`309`], and Corning [`55`] preserved)
- `primary_ms2_features`: `6,578` -> **`6,555`** (`4,611 Core [A=1,373 + B=3,238] + 1,944 Ext [C=1,944]`; **`2,213` `Level 1–4` [`33.8%`]**; `711` cross-container [`93.3%` `L1–4`]; **Corning `20/20 = 100.0%` `L1–4`**)
- `ms1_candidate_pool`: **`5,399`** (`Grade D`: `5,278 MS1_Only + 121 C_LowSignal_Only`)
- `spectra`: `11,125` -> **`11,092`** (`Pos_Core=7,027 [+57]`, `Neg_Core=213`, `Pos_Ext=9,862 [-33]`, `Neg_Ext=401`, `Level1_AuthStd=414`, `Quarantine=25`; `17,942` exported total, `0` 3-way parser defects)
- `actions`: `WARN=85 (+13) cmps / 204 (+14) feats`, `EXOG=80 (0) cmps / 152 (0) feats` (`0` Policy A2 violations), `SOLV=42`, `UNANN=10,610`
- Un-leaked LOPO (`2,879` queries: `80.9%` Top-1 any, `65.5%` `>=50 Da`, `59.4%` `>=85 Da`) & `13,124`-spectrum biological lipid decoy benchmark (`0 / 12,227 = 0.000%` FPR on `EXOG`/`SOLV`; Pos `4` [`>=85`] / `3` [`>=50`], Neg `0/0` on `UNANN`) verified with `0` regressions.

---

## [v0.4.0] — 2026-12-29
Public Web App MVP release (`webapp/`, React + TypeScript + Vite + Web Worker) paired with the public-sanitized `v0.3.1` Reference Database and static columnar bundle (`ref_db/web_bundle_v0.3.1.json.gz`, `2.74 MB`).

### Added
- **Client-Side Static Web App (`webapp/`, zero upload, no login):**
  - **Database Explorer**: Multi-facet search and filtering across 4 containers, 4 platforms, polarity, quality grades (`A`–`D`), Schymanski `Level 1–5`, elution profile, and 4-tier action labels, with interactive cross-platform & Level 1 standard spectrum comparison and 2D structure rendering.
  - **Spectrum Search**: Single-spectrum or batch `.msp`/`.mgf` matching (`>=50 Da` / `>=85 Da` precursor-excluded cosine & unweighted entropy similarity) with butterfly spectrum viewer.
  - **Table Screening**: In-browser feature-table screening (MS-DIAL, MZmine, XCMS, CSV/TSV) with SPLASH RT calibration, chance-match estimation, 4-tier verdict labeling, and CSV/report export.
  - **Downloads**: Versioned ZIP archives and SHA-256 manifest for all 8 tables, 11 spectral libraries, and SQLite database.
- **Public Packaging & Reproducibility (`pipeline/build_db/`):**
  - Added `build_public_files.py`, `build_web_bundle.py`, and `web_labels.py` to produce sanitized public release tables/libraries (`STD_RUN_XX` anonymized standard run codes) and deterministic `web_bundle_v0.3.1.json.gz`.
  - Refactored hardcoded machine paths across `pipeline/` to repo-relative paths and environment variables (`LIPIDCAT_ROOT`, `PROTEOWIZARD_DIR`, `THERMO_RAWFILEREADER_DIR`), and published repository under Apache License 2.0.

---

## [v0.3.1] — 2026-12-22
Targeted **Option 1 Corning Glass Curation Patch** built deterministically over `v0.3.0` via `pipeline/build_db/build_v0_3_1.py` and verified **`ALL_PASS` (`0` issues)** by independent `ref_db/audit/audit_v0_3_1.py`. Transparently positions Corning Glass as a **Legacy 2023 Single-Platform Bruker CSV Reference (`Grade C/D` only, `0` in `Core_AHigh`)** while resolving all 7 forensic findings from the complete 55-feature Corning Glass credibility audit.

### Fixed & Curated (All 7 Corning Glass Audit Findings)
- **Demoted `5` Noise-Corrupted / Chimeric Corning `B3` Spectra to `C_LowSignal` (`20 -> 15` Spotless Corning `B3` in `Extended`)**:
  - Updated `pipeline/annotations/build_corning_2023_cleaned_ms2.py` to demote `LCAT_MC_SPEC_00006` (`G0003` `TG 50:0` CID60 100% noise, fixing inverted grading), `LCAT_MC_SPEC_00014` (`G0009` `TG 54:0` CID60 noise causing `cos85=0.189` silent conflict), `LCAT_MC_SPEC_00023` (`G0012` CID60 100% noise), `LCAT_MC_SPEC_00036` (`G0021` CID20 impossible-MD noise), and `LCAT_MC_SPEC_00008` (`G0007` CID20 chimeric `204.160`).
  - Left **`15 / 15` spotless Corning `B3` spectra** (`8 Pos + 7 Neg` = `0.146%` of `10,296` `Extended`; `0` in `Core_AHigh`); `LCAT_MC_POS_0001/0003/0006/0012` cleanly demoted to `Grade D` (`C_LowSignal_Only`); `LCAT_E_POS_0637` (`G0009`) remains `Grade A`.
- **Decoupled `G0026`/`G0011` (`C31H62O` Palmitone) from Fisher `LCAT_MC_POS_0018` (`C31H65NO` Oxy-Alkylamine)**:
  - Preserved `LCAT_MC_POS_0018` strictly as `Fisher`-only (`Grade A`, `LCAT_MC_CMP_0004`, `C31H65NO`, `continuous_bleed`) and created `LCAT_MC_POS_0018_CORN` (`G0026`, `468.51430 [M+NH4]+`) grouped with `LCAT_MC_POS_0005` (`G0011`, `451.48760 [M+H]+`) in `LCAT_MC_CMP_0004_CORN` (`C31H62O` Palmitone, `Grade D`, `Level_3`, `UNANN`), preserving `100%` of `v0.3.0` (`11,976`) `feature_id`s (`+1` = `11,977`).
- **Protected `2` Missed `TG 52:0` Endogenous-Mimic Amine Adducts (`WARN_QUANT_INTERFERENCE`)**:
  - Annotated `G0043` (`LCAT_MC_POS_0029`, `[M+TEA+H]+` `-1.62 ppm`) and `G0045` (`LCAT_MC_POS_0030`, `[M+C5H13N+H]+` `+0.61 ppm`) co-eluting at `22.48 min` with `TG 52:0` (`G0002`) as `Level_2b` `WARN_QUANT_INTERFERENCE` (`72` mimic compounds / `190` features total).
- **Curated Newly Elucidated Corning Chemical Families (Strict Policy A2 -> `EXCLUDE_UNANNOTATED_LEACHABLE`, `<4.2 ppm`)**:
  - **`C31/C33/C35` Dialkyl Ketone Triad (`KMD_C2H4_POS_220`, strictly RT-monotonic `19.04 -> 19.88 -> 20.59m`; `105` total chains, `358` compounds):** `C31H62O` Palmitone (`LCAT_MC_CMP_0004_CORN`, `Level_3`), `C33H66O` Di-n-hexadecyl ketone (`LCAT_MC_CMP_0003`, `Level_2b`, clean `B3` `-NH3 -> 479.5180` on `G0015`), and `C35H70O` Stearone (`LCAT_MC_CMP_0009`, `Level_3`).
  - **Glycol Dibenzoate Plasticizers (`Level_3`, `UNANN`):** `C18H18O5` DEGDB (`LCAT_MC_CMP_0012`: `G0033`/`G0025`, `+4.12/+3.72 ppm`) and `C20H22O5` DPGDB (`LCAT_MC_CMP_0014` `G0030` `[M+ACN+NH4]+` `+3.24 ppm`; `LCAT_E_CMP_0282` `G0004`/`G0005` `[M+H]+`/`[M+Na]+` `+0.52/-3.65 ppm`).
  - **Published Paper Transparency (`G0013` / `LCAT_MC_POS_0007`):** Retained at `Level_5 UNANN` with explicit `annotation_rationale` documenting Canez & Li (2024) `Table S12` `+10 mDa` digit typo (`317.1262` vs the MS/MS target list `317.1162` = `DBP [M+K]+ +3.9 ppm`), alongside previously quarantined published DBP ringing ghosts `G0044`/`G0046`.
- **Orbitrap Mass Re-Anchoring (`6` shared features):** Re-anchored `LCAT_MC_POS_0001/0008/0010/0011/0018/0020` `canonical_mz` (`-3.77..+1.63 ppm`) onto Fisher/Axygen Orbitrap with `spectra.precursor_mz`, `prec_offset_ppm`, and `compounds.rep_mz` synced.

### Release Metrics (`v0.3.0` -> `v0.3.1`)
- `compounds`: `10,839` -> **`10,840`** (`A=1,309 / B=2,964 / C=1,804 / D=4,763`; `132` SMILES, `1,975` formulas; `105` homologue chains)
- `features`: `11,976` -> **`11,977`** (`11,673 Pos + 304 Neg`; `1,395` cross-container)
- `primary_ms2_features`: `6,582` -> **`6,578`** (`4,627 Core [A=1,375 + B=3,252] + 1,951 Ext [C=1,951]`; `2,193` `Level 1–4`; `711` cross-container [`93.3%` `L1–4`]; **Corning `20/20 = 100.0%` `L1–4`**)
- `ms1_candidate_pool`: `5,394` -> **`5,399`** (`Grade D`: `5,278 MS1_Only + 121 C_LowSignal_Only`)
- `spectra`: **`11,125`** (`Pos_Core=6,970`, `Neg_Core=213`, `Pos_Ext=9,895 [-5]`, `Neg_Ext=401`, `Level1_AuthStd=414`, `Quarantine=25`; `17,918` exported total, `0` 3-way parser defects)
- `actions`: `WARN=72 (+2) cmps / 190 (+2) feats`, `EXOG=80 (0) cmps / 152 (0) feats` (`0` Policy A2 violations), `SOLV=42`, `UNANN=10,646`
- Un-leaked LOPO (`2,881` queries: `81.1%` Top-1 any, `65.6%` `>=50 Da`, `59.4%` `>=85 Da`) & `13,124`-spectrum biological lipid decoy benchmark (`0 / 12,227 = 0.000%` FPR on `EXOG`/`SOLV`; `4` Pos / `0` Neg on `UNANN`) unchanged with `0` regressions.

---

## [v0.3.0] — 2026-12-22
Major **Chemical Annotation, Schymanski Level 1–5 Stratification & Level 1 Authentic Standards** release built end-to-end over `v0.2.0` via `pipeline/build_db/build_v0_3_0.py` and verified **`ALL_PASS` (`0` issues)** by independent `ref_db/audit/audit_v0_3_0.py`.

### Added
- **8th Relational Table & Supplementary Spectral Library — `level1_authentic_standards` (`414` Spectra)**:
  - Extracted `414` clean multi-CE (`CID20=140 / CID40=140 / CID60=134`) empirical authentic standard spectra from `89` vendor injections (`327` Agilent 6546 Q-TOF + `87` Bruker maXis II Q-TOF: `STD_PPG_DIOL=229`, `STD_PDMS_CYCLIC=87`, `STD_TRITON_X100=42`, `STD_PPG_DEHYD=29`, `STD_TRITON_DIOCTPH_EO=15`, `STD_TRITON_MINOR_EO=12`) via `pipeline/annotations/extract_contaminant_standards_l1.py`.
  - Exported strictly separated `LipidCAT_v0.3.0_Level1_Authentic_Standards.{msp,mgf}` (`LIBRARY_ROLE=LEVEL1_AUTHENTIC_STANDARDS_SUPPLEMENTARY`, `SCHYMANSKI_LEVEL=Level_1`) without mixing into empty-container `primary_ms2_features`.
- **Full Schymanski Level 1–5 Stratification & Multi-Engine Chemical Annotation (`90.6%` Priority / `93.3%` Cross-Container Coverage)**:
  - Added `schymanski_level`, `annotation_source`, `sirius_canopus_class`, `elution_profile`, and `annotation_rationale` across compound/feature tables and exported MSP/MGF metadata (`VERSION=v0.3.0`).
  - Annotated **`1,635 / 1,804` (`90.6%`)** of the priority unannotated union and **`665 / 713` (`93.3%`)** of cross-container Primary MS2 features to **`Level 1–4`** (`2,193 / 6,582 = 33.3%` of all Primary MS2; `2,041 / 10,839` compounds; `132` RDKit-verified SMILES; `1,967` exact-mass-verified formulas; `0` empty formulas on `Level_1`/`2a`/`2b`/`4`).
  - Combined `4` annotation tiers: (1) Level 1 authentic standards (`11` strict compound matches incl. `Dicyclohexylamine` `LCAT_E_POS_0627` & Cyclic PDMS `D9/D14/D15/D16/D17/D19` + `36` L2b PDMS MS1+RT), (2) Tier 2 open/reference spectral matching (`18` libraries, `168,958` LC-HRMS spectra; `0` NIST spectra redistributed; `219` manually triaged hits), (3) `SIRIUS 6.6.4` (`PlastChemV030` `11,786` structures + `NORMAN` + `PUBCHEM` + `CSI:FingerID` + `CANOPUS`, `670` features with `sirius_canopus_class`) + `msbuddy 2.1.2` (`240` L4 formulas), and (4) manual chemist elucidation across Top `35` continuous eluters (`623` slices) and Top `50` molecular-network hubs (`1,227` features = `232` solved members + `995` family fills).
- **Explicit Policy Governance (A2, A3, A4, D1)**:
  - **Policy A2 (Strict Exogenous Action Gating):** Promoted **`+59`** new `EXCLUDE_CONFIRMED_EXOGENOUS` compounds (`11` `Level_1` + `48` `Level_2a`) / **`+87`** features (`13` `Level_1` + `74` `Level_2a`) with **`0` `Level_2b–5` leaks** (`80` cmp / `152` feat total). Expanded `WARN_QUANT_INTERFERENCE` by `+23` newly verified endogenous lipid/steroid mimics (`70` cmp / `188` feat total, incl. `TG 49:0/56:0/54:1`, `DG 34:0/36:0`, late-RT `MG-H2O`, `Myristamide`, `FA 16:1`, `LCAT_MC_POS_0010`/`0010_S2`, `LCAT_E_POS_0433`, `0491`, `1298`).
  - **Policy A3 (Conservative Adduct Grouping & Resolver):** Grouped `529` same-container adduct families (`603` features regrouped, `0` legacy `LCAT_E_CMP_*` merges) and resolved `480` adduct assignments -> `312/312` `Level_1`/`Level_2a` curated adducts `<10 ppm` (max `7.16 ppm`), `0` `Level 1–4` formula-adduct contradictions.
  - **Policy A4 (`elution_profile`):** Tagged `1,444` continuous-bleed features (`1,028` Primary MS2) vs `10,532` chromatographic peaks (`5,554` Primary MS2) while preserving `100%` of `v0.2.0` (`11,975`) and `v0.1.3` (`1,572`) `feature_id`s.
  - **Policy D1 (Paper PPG Negative Disproof):** Downgraded `P0072` (`LCAT_E_POS_0107`) and `P0071` (`LCAT_E_POS_0106`) to `Unannotated_Paper_Discrepancy` + `EXCLUDE_UNANNOTATED_LEACHABLE` after authentic PPG standard disproof.

### Fixed & Hardened
- **Clean Split & Estradiol Mimic Protection (`LCAT_MC_POS_0010` + `LCAT_MC_POS_0010_S2`):** Split chimeric `3.59m` (`LCAT_MC_SPEC_03366`, `Galaxolidone` / low-CE Estradiol spectral mimic) vs `3.09m` (`LCAT_MC_SPEC_03365`, `Estradiol` phenolic steroid mimic) and protected both under `WARN_QUANT_INTERFERENCE`, cutting Pos biological lipid decoy false positives **5.25×** (`21 -> 4`) while maintaining **`0 / 12,227` (`0.000%` FPR)** on `EXCLUDE_CONFIRMED_EXOGENOUS`.
- **Pre-Stage & Independent Audit Remediation:** Demoted `6` same-instrument `|dRT| > 0.40m` spectra, `9` `59.0604`-BP + sub-15% FMD/`212 Da` ghosts (`05387`, `06357`), and `8` `BP_is_FMD` ghosts (`LCAT_E_SPEC_01921`) out of `Core_AHigh`; split unrelated sibling `LCAT_E_POS_1276` (`187.1441`) out of `Dicyclohexylamine` (`LCAT_E_CMP_0195`); synced `LCAT_E_POS_0491` & `LCAT_MC_POS_1298` metadata; verified `0` conflicted primary representatives and **`104`** strictly RT-monotonic `>=3`-member homologue chains (`355` compounds).

### Benchmarks & Validation (`ref_db/audit/v0_3_0_audit_report.md`)
- **Un-Leaked LOPO** (`2,881` queries, raw `obs_prec_mz` + per-spectrum `dionex_rt_min`, `±10 ppm / ±0.30 min`): Pooled `81.1%` Top-1 any, **`65.6%`** `>=50 Da Cos >= 0.70` (`59.4%` `>=85 Da`); Fisher 2-Orbitrap median `cos50 = 0.910–0.914`; Eppendorf 4-plat Pos `74.2–84.3%` / Neg `79.2–93.1%`.
- **External `13,124` Open-License Biological Lipid Decoy Benchmark** (RT-free worst-case, `Cos >= 0.70`): **`0 / 12,227` (`0.000%` FPR)** vs `EXCLUDE_CONFIRMED_EXOGENOUS` (`80` cmps) & `EXCLUDE_SOLVENT_BACKGROUND` (`42` cmps); **`0 / 4,901` (`0.000%`)** Neg and **`4 / 7,326` (`0.055%` @ `>=85 Da`) / `3 / 7,326` (`0.041%` @ `>=50 Da`)** Pos vs `EXCLUDE_UNANNOTATED_LEACHABLE` (`0` Estradiol, TG, DG, MG, PL, SM, or Bile Acid false exclusions).

### Release Metrics (`v0.2.0` -> `v0.3.0`)
- `compounds`: `11,440` -> **`10,839`** (`A=1,309 / B=2,964 / C=1,807 / D=4,759`; `132` SMILES, `1,967` formulas)
- `features`: `11,975` -> **`11,976`** (`11,672 Pos + 304 Neg`; `1,396` cross-container)
- `primary_ms2_features`: `6,585` -> **`6,582`** (`4,627 Core [A=1,375 + B=3,252] + 1,955 Ext [C=1,955]`; `2,193` `Level 1–4`; `713` cross-container [`93.3%` `L1–4`])
- `ms1_candidate_pool`: `5,390` -> **`5,394`** (`Grade D`: `5,277 MS1_Only + 117 C_LowSignal_Only`)
- `spectra`: `11,125` -> **`11,125`** (`Pos_Core=6,970`, `Neg_Core=213`, `Pos_Ext=9,900`, `Neg_Ext=401`, `Quarantine=25`)
- `level1_authentic_standards`: new -> **`414`** (`Level1_Authentic_Standards.{msp,mgf}`)
- `feature_container_evidence`: `13,534` -> **`13,535`** | `quarantine_artifacts`: **`16`**

---

## [v0.2.0] — 2026-12-22
First unified **4-container multi-platform** release integrating **Eppendorf** (4 platforms, Pos+Neg), **Fisherbrand** (Exploris Apr 2026 AcquireX + QE HF Jan 2026 Top8 DDA, Pos-only), **Axygen** (Exploris Apr 2026 AcquireX + QE HF Jan 2026 `sHCD20 <=550 Da`, Pos-only), and **Corning Glass** (2023 Bruker rescued CSV, Pos+Neg, strictly `Grade C / Extended`). Rebuilt end-to-end via `pipeline/build_db/build_v0_2_0.py` and verified **`ALL_PASS` (`0` issues)** by independent `ref_db/audit/audit_v0_2_0.py`.

### Added
- **Unified 3-Dimension Explicit Schema + 7th Normalized Table (`feature_container_evidence`)**:
  - Added `in_original_paper`, `paper_containers`, `quality_grade` (`A/B/C/D`), `endogenous_analogue_status` (strict 1:1 with 4-tier `recommended_action`), `containers_list`, `n_containers`, `is_cross_container`, and `legacy_v013_feature_id` across feature/compound tables, plus `spec_quality`, `containers_list`, and `rt_extrapolated_gt25m` on `spectra`.
  - Added `feature_container_evidence` (`13,534` rows across `Fisher=8,626`, `Axygen=3,281`, `Eppendorf=1,572`, `Corning=55`; `1,396` cross-container features, `713` cross-container Primary MS2).
  - **100% `v0.1.3` ID Stability**: Preserved all `1,572 / 1,572` `LCAT_E_*` feature IDs, `1,048` `LCAT_E_CMP_*`, and `2,626` `LCAT_E_SPEC_*` with `0` drift; new multi-container entries use deterministic `LCAT_MC_*` IDs.
- **Multi-Container Expansion & Lean Admission Policies**:
  - Added Fisherbrand (`5,100` Primary MS2 / `8,626` total), Axygen (`1,597` Primary MS2 / `3,281` total), and Corning Glass (`25` Primary MS2 [`0` Corning 2023 CSV spectra in `Core_AHigh`] / `55` total; `2` DBP late-lobe ringing ghosts `G0044`/`G0046` quarantined -> `16` total `quarantine_artifacts`).
  - Applied MS2 cross-container merge guard (`<=10 ppm`, `<=0.40 min`, `max(cos85, cos50) >= 0.50`, blocking `199` co-eluting isomer collisions such as `Palmitamide` vs `LCAT_E_POS_0433` and `G0006` vs `LCAT_E_POS_0261`) and connected-component cross-platform conflict partitioning (`38` split spectra guarded out of `Core_AHigh`, incl. `LCAT_E_POS_0045`).
  - Applied lean `Grade D` (`ms1_candidate_pool`) cap (`5,390` features: Eppendorf/Corning `D` + `543` cross-container + `3,931` strict `>=10x` 2-platform candidates) and Exploris `550–1000 Da` QE HF MS1 `FC >= 3.0` rescue gate (blocking Apr-2026 unsaturated human-plasma TG carryover `TG 52:2/54:2/50:1/52:1/52:3/54:5` & `DG 32:0`).

### Fixed & Hardened (Phase 1A/1B/1C Upstream & Build Patches)
- **Exploris Apr 2026 Shifted RF Spike (`m/z 226.5955`)**: Unified Exploris RF notch widened to **`[226.50–226.92]`** applied *before* base-peak/SNR/0.5% normalization across `step3_exploris2026_ms2_libraries.py` and filtered `620` MS1 noise features in `step2` (`0` Exploris RF226 peaks across all `11,125` spectra!).
- **QE HF Jan 2026 FT/Electronic Noise & Unlinked Bleed Guard**: Notched the `305.090–305.130` (`21.7 mDa`) symmetric RF doublet, enforced `max_ms2_bp >= 15,000` + `FMD_ge3 == 0` (eliminating `1,102` FT-noise `A_High` spectra), and blocked unlinked continuous blank bleeds (`0` `Atmer 163` `288.29/316.32` bleeds in `Core_AHigh`).
- **2-Pass Cross-LC LOWESS RT Refit**: Refit `exploris_2026_rt_mapping.csv` on `1,320` direct QE HF ↔ Exploris MS2-confirmed anchors (`LOOCV MAE: 0.431 -> 0.190 min`, `<=3 min` bias reduced `19x` to `+0.0195 min`).
- **Expanded Endogenous-Mimic & Confirmed-Exogenous Annotations**: Promoted saturated `TG 46:0 / 48:0 (LCAT_E_POS_0660) / 50:0 / 52:0 / 54:0`, `Palmitamide (NAH 16:0)`, and `Oleic/Stearic acid [M-H2O+H]+` to `WARN_QUANT_INTERFERENCE` (`47` cmp / `145` feat); upgraded shared `DBP` (`CMP_0308`), `MBP` (`CMP_0311`), and Corning borosilicate clusters to `EXCLUDE_CONFIRMED_EXOGENOUS` (`23` cmp / `67` feat).
- **MSP/MGF Metadata Hygiene**: Deduplicated `(feature_id, instrument, acq_mode, collision_energy)` across containers (`0` duplicate keys) and `,`-escaped multi-value MSP `COMMENT:` fields (`CONTAINERS=Eppendorf,Fisher`, `PAPER_ID=P0001,P0007`) for `0`-defect 3-way `matchms`/`pyteomics` round-trip.

### Benchmarks & Validation (`ref_db/audit/v0_2_0_audit_report.md`)
- **Un-Leaked LOPO** (`2,888` queries, raw `obs_prec_mz` + per-spectrum `dionex_rt_min`, `±10 ppm / ±0.30 min`): Pooled `81.2%` Top-1 any, **`65.6%`** `>=50 Da Cos >= 0.70` (`59.3%` `>=85 Da`); Fisher 2-Orbitrap median `cos50 = 0.911–0.914` (`>=0.50`: `76.4–78.4%`); Eppendorf 4-plat `74.2–93.1%`.
- **External `13,124` Open-License Biological Lipid Decoy Benchmark** (RT-free worst-case, `Cos >= 0.70`): **`0 / 12,227` (`0.000%` FPR)** vs `EXCLUDE_CONFIRMED_EXOGENOUS` & `EXCLUDE_SOLVENT_BACKGROUND`; **`0 / 4,901` (`0.000%`)** Neg and **`21 / 7,326` (`0.287%` @ `>=85 Da`) / `15 / 7,326` (`0.205%` @ `>=50 Da`)** Pos vs `EXCLUDE_UNANNOTATED_LEACHABLE` (all from `4` documented synthetic unannotated features; `0` biological TGs/DGs/MGs/PLs/SMs/Bile Acids; `Tripalmitin` FP = `0`).

### Release Metrics (`v0.1.3` -> `v0.2.0`)
- `compounds`: `1,048` -> **`11,440`** (`A=1,329 / B=3,166 / C=1,872 / D=5,073`)
- `features`: `1,572` -> **`11,975`** (`11,671 Pos + 304 Neg`; `1,396` cross-container)
- `primary_ms2_features`: `567` -> **`6,585`** (`4,635 Core [A=1,378 + B=3,257] + 1,950 Ext [C=1,950]`; `713` cross-container)
- `ms1_candidate_pool`: `1,005` -> **`5,390`** (`Grade D`)
- `spectra`: `2,626` -> **`11,125`** (`Pos_Core=6,990`, `Neg_Core=213`, `Pos_Ext=9,913`, `Neg_Ext=401`, `Quarantine=25`)
- `quarantine_artifacts`: `14` -> **`16`** (`13` ringing ghosts + `3` SPLASH TG(d7))
- `feature_container_evidence`: new -> **`13,534`**

---

## [v0.1.3] — 2026-12-21
End-to-end reproducible quality-hardening & empirical-audit remediation release (`pipeline/build_db/build_v0_1_3.py`, verified `ALL_PASS` with `0` issues). Established honest **Bruker-seeded cross-platform validation** framing, strict purity-verified `Core_AHigh` gating (`B3_UnverifiedPurity_2023CSV`, `B4_OffRT`, unverified 1-frag demotion, `2-vs-2` conflict guard), 4-tier action labels (`EXCLUDE_SOLVENT_BACKGROUND`), expanded `431`-row SPLASH screen, widened Exploris RF226 `[226.68–226.92]` notch, un-leaked LOPO (`427` queries, `86.0%` `>=85 Da` / `82.0%` `>=50 Da`), and open-license `13,124`-spectrum external biological lipid decoy benchmark (`0.000%` FPR vs confirmed exogenous/solvent).

### Release Metrics (`v0.1.2` -> `v0.1.3`)
- `compounds`: `1,178` -> **`1,048`** | `features`: `1,589` -> **`1,572`** (`567` Primary MS2 + `1,005` MS1 Candidate Pool)
- `spectra`: `2,720` -> **`2,626`** (`Pos_Core=740`, `Neg_Core=213`, `Pos_Ext=1,465`, `Neg_Ext=394`, `Quarantine=25`)
- `quarantine_artifacts`: `39` -> **`14`** (`11` Bruker ghosts + `3` SPLASH TG(d7))

---

## [v0.1.2] — 2026-12-17
Schema & universal-standard release establishing the multi-container **3-tier action policy** and explicit **Primary MS2 Library vs MS1 Candidate Pool** separation (`574` Primary MS2 + `1,015` MS1 Candidate Pool = `1,589` features, `1,178` compounds, `2,720` spectra).

---

## [v0.1.1] — 2026-12-16
Patch release merging Paper 268 duplicate C12-LAS (`P0151`/`P0156`) and exporting canonical Orbitrap `PRECURSORMZ` / `PEPMASS` across MSP/MGF (`1,178` compounds, `1,589` features, `2,720` spectra).

---

## [v0.1.0] — 2026-12-16 (Initial Baseline)
Initial unified 4-platform Eppendorf microcentrifuge tube reference database (`1,179` compounds, `1,590` features, `2,728` spectra, `39` quarantined artifacts).
