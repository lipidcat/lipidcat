# Lipid CAT Reproducible Pipeline

Reusable, modular Python scripts for building, annotating, auditing, and benchmarking the **Lipid CAT Reference Database** (`ref_db/`, currently **`v0.3.2`** — 4-container Chemical Annotation, Level 1 Authentic Standards, Corning Glass Curation, Chromatographic Tail Consolidation, In-DB `Level_2b` Propagation & False-Conflict Cleanup covering Eppendorf, Fisherbrand, Axygen, and Corning Glass) directly from native vendor mass spectrometry raw files across 4 LC-HRMS/MS platforms.

> **Experimental Framing & Reproducibility (`v0.3.2`):**
> - **Eppendorf (4 platforms, Pos+Neg):** Bruker maXis II Q-TOF discovery/UBQ seed + **Bruker-seeded cross-platform validation** (Agilent 6546 Targeted CID40, Thermo QE HF m/z-windowed Targeted Inclusion sHCD, Thermo Exploris 240 Targeted sHCD).
> - **Fisherbrand & Axygen (2 Orbitrap platforms, Pos-only):** Exploris Apr 2026 AcquireX iterative-exclusion ddMS2 (`150–1500 Da`, lock-mass calibrated) + QE HF Jan 2026 Untargeted Top8 DDA (`158–1500 Da` Fisher `sHCD20/40`; `<=550 Da` MS2 / `<=1000 Da` MS1 Axygen `sHCD20`).
> - **Corning Glass (Legacy 2023 Single-Platform Bruker CSV Reference — `Grade C/D` only, `0` in `Core_AHigh`):** Bruker maXis II 2023 pre-extracted CSV (`15/15` spotless `B3_UnverifiedPurity_2023CSV` spectra in `Extended` after `v0.3.1` demotion of `5` noise/chimeric spectra; `2` published DBP ringing ghosts `G0044`/`G0046` quarantined; `G0013` Table S12 `+10 mDa` digit typo documented).
> - **Level 1 Authentic Standards (`414` Spectra):** Extracted from `89` vendor standard injections (`Agilent 6546` + `Bruker maXis II`, `CID 20/40/60 eV`) and exported in strictly separated `level1_authentic_standards` tables and `Level1_Authentic_Standards.{msp,mgf}`.
> - All Stage 1 extractors, Stage 2 annotation/decontamination engines, Stage 3 unified database builders (`build_v0_3_2.py` + `self_audit_v0_3_2.py`), and `pipeline/audit/` scripts use repo-relative workspace paths. Independent verification lives in `ref_db/audit/audit_v0_3_2.py`.

---

## Directory Layout (`69` Python Scripts + `ref_db/audit/audit_v0_3_2.py`)

```text
pipeline/
├── README.md
├── readers/                         # 4 direct native vendor binary readers (zero msconvert bloat)
│   ├── baf_reader.py                # Bruker maXis II (.d / analysis.baf via baf2sql_c.dll)
│   ├── agilent_reader.py            # Agilent 6546 Q-TOF (.d via MassSpecDataReader.dll + Marshal.Copy)
│   ├── thermo_qehf_raw_io.py        # Thermo Q Exactive HF (.raw via RawFileReader.dll GetCentroidStream)
│   └── thermo_exploris_raw_helper.py# Thermo Exploris 240 (.raw via RawFileReader.dll)
├── platform_extractors/             # 28 per-platform MS1 alignment, lockmass & MS2 consensus pipelines
│   ├── bruker/                      # step2_ms1_align.py, step3_targeted_ms2.py, step4_dda_ms2.py, step5_compare_si.py
│   ├── agilent/                     # step1_inspect_metadata.py, step2_ms1_pipeline.py, step3_targeted_ms2_pipeline.py, step4_cross_platform_compare.py
│   ├── qehf/                        # Eppendorf: extract_cache.py, fix_cached_ms2_prec.py, ms2_consensus.py, stageA_analyze.py, stageB_build.py, stageB_cross_platform_ms2.py, self_audit.py
│   │                                # Fisher/Axygen (v0.2.0): extract_fisher_axygen_cache.py, build_fisher_axygen.py (305.09-305.13 notch, BP>=15k, FMD_ge3==0, unlinked blank-bleed guard)
│   └── exploris/                    # Eppendorf: step1_inventory_qc.py, step2_ms1_stitching.py, step3_ms2_libraries.py, step4_cross_lc_and_compare.py, self_audit.py
│                                    # Fisher/Axygen (v0.2.0): pilot_exploris_2026_lockmass.py, step1_exploris2026_lockmass_qc.py, step1b_exploris2026_refine_lockmass.py,
│                                    #   step2_exploris2026_ms1_align.py, step3_exploris2026_ms2_libraries.py (unified RF226 [226.50-226.92]), step4_exploris2026_rt_and_report.py (2-pass 1,320-anchor LOWESS)
├── annotations/                     # 9 upstream rescue, decontamination, Level 1 standards & multi-engine annotation scripts
│   ├── build_bruker_2023_cleaned_ms2.py             # Clean 2023 Eppendorf Bruker 20/40/60 eV CSV rescue (B3_UnverifiedPurity_2023CSV)
│   ├── build_corning_2023_cleaned_ms2.py            # Clean 2023 Corning Glass Bruker CSV rescue (2 ghosts G0044/G0046 quarantined; 5 junk B3 demoted -> 15 spotless B3)
│   ├── build_decontamination_lists.py               # Expanded 14 SPLASH standards (431 M0/M+1/M+2 rows) + Paper SI1 Tables S1–S3 solvents (154 rows)
│   ├── build_annotations.py                         # RDKit-verified SMILES/InChIKey (37 curated Eppendorf structures + BTAC-228 C25H54N+) + Keller2008 hints
│   ├── extract_contaminant_standards_l1.py          # v0.3.0: Extract 414 Level 1 authentic standard spectra (89 Triton/PPG/PDMS runs) & match Ref DB
│   ├── run_tier2_spectral_matching.py               # v0.3.0: Tier 2 matching against 18 experimental libraries (168,958 spectra; LMSD bio-trap + PlastChem flags)
│   ├── run_tier3_formula_suspects_and_sirius_prep.py# v0.3.0/v0.3.2: Tier 3 msbuddy 2.1.2, NORMAN SLE/PlastChem suspects, KMD chains, Top-50 hubs & conflict-aware SIRIUS 6 MGF prep
│   ├── parse_sirius6_v030.py                        # v0.3.0: Parse SIRIUS 6.6.4 (PlastChemV030 + NORMAN + PUBCHEM + CSI:FingerID + CANOPUS) outputs
│   └── verify_manual_elucidation.py                 # v0.3.0: Automated RDKit + Policy A2 + mass-accuracy verifier for manual chemist triage & Hubs #01–#50
├── build_db/                        # 19 SemVer unified Lipid CAT Ref DB builders, self-audits & packagers
│   ├── build_v0_1_{0,1,2,3}.py      # Historical Eppendorf builders (v0.1.0 – v0.1.3)
│   ├── self_audit_v0_1_{0,1,2,3}.py # Historical Eppendorf self-audits
│   ├── build_v0_2_0.py              # 4-container v0.2.0 builder (hardened with deterministic QE HF anchor dedup & CE-regime conflict guard)
│   ├── self_audit_v0_2_0.py         # Historical v0.2.0 self-audit
│   ├── build_v0_3_0.py              # Historical v0.3.0 Chemical Annotation builder
│   ├── self_audit_v0_3_0.py         # Historical v0.3.0 self-audit
│   ├── build_v0_3_1.py              # Historical v0.3.1 Corning Glass Curation Patch builder
│   ├── self_audit_v0_3_1.py         # Historical v0.3.1 self-audit
│   ├── build_v0_3_2.py              # Active deterministic v0.3.2 builder (tail consolidation, Level_2b propagation, false-conflict cleanup) -> ref_db/
│   ├── self_audit_v0_3_2.py         # Active v0.3.2 automated self-audit (8-table parity, Policy A2/D1, tail/propagation/conflict gates & 3-way MSP/MGF)
│   ├── build_public_files.py        # Public release sanitizer & SHA256 fingerprint verifier -> webapp/release/
│   ├── build_web_bundle.py          # Static web app columnar bundle builder -> ref_db/web_bundle_v0.3.2.json.gz
│   └── web_labels.py                # Short compound names and chemical class groupings for the web app
└── audit/                           # 9 cross-platform synthesis, pilot screening, dashboard & platform audit suites
    ├── four_platform_synthesis.py   # 4×4 MS2 similarity matrix, Paper 268 UBQ recall, cross-LC RT transferability
    ├── audit_agilent.py             # Independent Agilent 6546 audit
    ├── audit_exploris.py            # Independent Exploris 240 audit
    ├── audit_qehf_stageB.py         # Independent QE HF Stage B audit
    ├── audit_v0_1_0_inputs.py       # Upstream 2023 Bruker + SPLASH + solvent audit
    ├── audit_v0_1_0_annotations.py  # RDKit structure & endogenous-mimic audit
    ├── audit_v0_1_0_comprehensive.py# Historical v0.1.0 comprehensive audit archive
    ├── pilot_human_serum_screening.py   # Pilot real human serum lipidome screening (4-tier action aware)
    └── build_eppendorf_dashboard_html.py# Zero-CDN 4-tab interactive HTML dashboard builder
```

---

## Core Engineering, Annotation & Trap-Defense Standards (`v0.3.2`)

1. **Direct Vendor Binary Access:** Eliminates slow intermediate `.mzML` conversions while matching vendor centroiding (`baf2sql_c.dll`, Agilent `MassSpecDataReader.dll` + `MsdrPeakFilter`, Thermo `RawFileReader.dll` `GetCentroidStream` with zero re-centroiding on Orbitrap FT scans).
2. **Hardware Artifact Suppression, Pre-Stage QC, Corning Curation & `v0.3.2` Hardening:**
   - Quarantines all `13` Bruker Q-TOF MCP ringing ghost peaks (`11` Eppendorf + `2` Corning `G0044`/`G0046`), guards Thermo `Monoisotopic M/Z`, suppresses Orbitrap eFT `<20 mDa` splits, notches Exploris `RF226 [226.50–226.92]` before normalization (`0` peaks across all `11,092` spectra), and notches QE HF `305.090–305.130` with `max_ms2_bp >= 15,000`, `FMD_ge3 == 0`, `BP_is_FMD == 0`, `59.0604`-BP ghost demotion, same-instrument `|dRT| <= 0.40 min`, and `Atmer 163` bleed guards.
   - `v0.3.1` Corning Glass patch demotes `5` noise/chimeric 2023 CSV spectra (`00006/00008/00014/00023/00036`) to `C_LowSignal` (`15/15` spotless Corning `B3` in `Extended`, `0` in `Core_AHigh`), decouples `G0026`/`G0011` (`C31H62O` Palmitone) from Fisher `LCAT_MC_POS_0018` (`C31H65NO`), re-anchors `6` shared features onto Orbitrap `canonical_mz`, and transparently documents the Canez & Li (2024) `Table S12` `+10 mDa` typo on `G0013`.
   - `v0.3.2` retires `23` verified monotonic post-peak chromatographic tails (`33` spectra, tracked in `ref_db/audit/v0_3_2_tail_consolidation.csv`), clears `73` false low-CE vs high-CE MS2 conflicts (`80` spectra; `LCAT_MC_POS_0180` & `0122` restored to `Grade A Core`; `n_unflagged_lt03_core == 0`; `13,512/13,512` FCE grade parity), and hardens upstream `build_v0_2_0.py` (deterministic QE HF anchor selection & CE-regime conflict guarding) and `run_tier3_formula_suspects_and_sirius_prep.py` (`best_purity_spec()` non-conflicted ranking).
3. **Zero-Leak Decontamination, Biological Lipid Safety & Policy A2/D1:**
   - Screens `14` deuterated SPLASH standards across `431` M0/M+1/M+2 rows (`3` TG(d7) ions quarantined; `0` leaks) and retains Paper SI1 solvent overlaps (`42` cmps / `51` feats) transparently under `EXCLUDE_SOLVENT_BACKGROUND`.
   - **Strict Policy A2:** Only `Level_1` and verified `Level_2a` exogenous compounds may be promoted to `EXCLUDE_CONFIRMED_EXOGENOUS` (`80` cmps / `152` feats, `+59` vs `v0.2.0`, `+0` vs `v0.3.0`/`v0.3.1`, `0` violations); all `Level_2b`–`Level_5` synthetic leachables (incl. `v0.3.2` exogenous propagated `Level_2b` compounds and curated Corning dialkyl ketones & glycol dibenzoates) remain safely in `EXCLUDE_UNANNOTATED_LEACHABLE`.
   - **Endogenous Mimic Protection (`85` cmps / `204` feats):** Protects saturated/unsaturated lipid mimics (`TG 46:0–56:0`, incl. Corning `TG 52:0` amine adducts `G0043`/`G0045`, `DG 34:0/36:0`, `MG`, `FA`, `NAH`, `Cholestadiene`), split `LCAT_MC_POS_0010` / `0010_S2` (`Galaxolidone` / low-CE `Estradiol` spectral mimic), and `+13` newly propagated `v0.3.2` endogenous-mimic `Level_2b` compounds (`+14` features) under `WARN_QUANT_INTERFERENCE` (`0.000%` FPR on `EXCLUDE_CONFIRMED_EXOGENOUS`).
   - **Policy D1 Negative Disproof:** Transparently flags paper PPG discrepancies (`P0072`, `P0071`) as `Unannotated_Paper_Discrepancy` when disproved by authentic Level 1 standards.
4. **Multi-Engine Schymanski Level 1–5 Annotation, Policy A3 & Policy A4:**
   - Integrates authentic Level 1 standards (`414` spectra), `18` open/reference libraries (`0` NIST spectra redistributed), `SIRIUS 6.6.4` (`PlastChemV030` + `NORMAN` + `PUBCHEM` + `CSI:FingerID` + `CANOPUS`), `msbuddy 2.1.2`, manual chemist elucidation, and `v0.3.2` high-cosine in-DB `Level_2b` propagation (`93.3%` cross-container / `100.0%` Corning / `33.8%` all Primary MS2 `L1–L4` coverage; `0` empty formulas across `L1/L2a/L2b/L4`).
   - Enforces deterministic adduct-vs-formula mass resolution (`312/312` `L1/L2a` curated adducts `<10 ppm`, max `7.16 ppm`; all `24` propagated `L2b` features `<=4.53 ppm`; `0` `L1–L4` contradictions), Policy A3 conservative adduct grouping (`0` `LCAT_E_CMP_*` merges), Policy A4 `elution_profile` tagging (`1,444` `continuous_bleed`), and `105` strictly RT-monotonic `>=3`-member homologue chains (`358` compounds).
5. **Independent Validation (`ref_db/audit/audit_v0_3_2.py`):**
   - Runs 8-table parity, Policy A2/D1 & `0`-NIST checks, frozen-snapshot `v0.1.3`/`v0.2.0`/`v0.3.0`/`v0.3.1` ID stability (graceful on public clones without local snapshots), explicit tail-consolidation / `Level_2b`-propagation / conflict-cleanup & Corning checks, 3-way MSP/MGF round-trip across all `17,942` exported spectra (`414` Level 1 AuthStd included), un-leaked LOPO retrieval (`2,879` queries), and worst-case RT-free FPR benchmarking against `13,124` curated open-license experimental biological lipid spectra (`CC-BY-4.0` / `CC0-1.0`).

## Environment Requirements

- **OS:** Windows (required for native vendor `.dll` readers in `readers/`).
- **Python 3.11+:** `numpy`, `pandas`, `scipy`, `pyarrow`, `pyopenms`, `ms_entropy`, `matchms`, `pyteomics`, `rdkit`, `msbuddy`, `openpyxl`, `xlrd`, `pythonnet`.
- **External Tools (Annotation Stage):** Portable `SIRIUS 6.6.4` (CLI with `PlastChemV030` custom DB + `CSI:FingerID` + `CANOPUS`).
- **Vendor DLLs (configured via environment variables):**
  - `PROTEOWIZARD_DIR`: ProteoWizard directory containing Agilent MHDAC (`MassSpecDataReader.dll`) and Bruker (`baf2sql_c.dll`), or detected automatically when `msconvert` is on `PATH`.
  - `THERMO_RAWFILEREADER_DIR`: Directory containing `ThermoFisher.CommonCore.Data.dll` and `ThermoFisher.CommonCore.RawFileReader.dll`.
  - `LIPIDCAT_ROOT` (optional): Override repository root path (defaults to auto-detected repo root).
