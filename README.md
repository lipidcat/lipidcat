# Lipid CAT

**Lipid CAT** (**Lipid**omics **C**ontaminant **A**tlas & **T**oolkit) is an open, cross-platform reference database and zero-upload browser web app for identifying and filtering laboratory container leachables in LC-HRMS/MS lipidomics.

- **Current Release:** `v0.4.0` Web App + **`v0.3.2`** Multi-Container Reference Database
- **Web App:** https://lipidcat.github.io · https://lipidcat.lipidplus.org *(runs 100% locally in your browser — no login, no server upload)*
- **License:** [Apache License 2.0](LICENSE)

---

## Overview

Plastic and glass sample-handling consumables leach stabilizers, plasticizers, surfactants, polymers, and slip agents during lipid extraction, causing false-positive lipid annotations and quantitative interference. Lipid CAT provides:

1. **Multi-Platform, Multi-Container Reference Database (`ref_db/`, `v0.3.2`):**
   - **4 Containers:** Eppendorf (4 platforms, Pos + Neg), Fisherbrand (2 Orbitraps, Pos-only), Axygen (2 Orbitraps, Pos-only), and Corning Glass (Legacy 2023 Bruker single-platform CSV reference, `Grade C/D` only, `0` in `Core_AHigh`).
   - **4 LC-HRMS/MS Platforms:** Bruker maXis II Q-TOF, Agilent 6546 Q-TOF, Thermo Q Exactive HF, and Thermo Orbitrap Exploris 240. Child spectra are stored per `(instrument, acq_mode, collision_energy)` without cross-instrument merging.
   - **8-Table Normalized Schema + Standard Spectral Libraries:**
     - **Primary MS2 Library (`primary_ms2_features`):** **`6,555`** features (`4,611` Core `A/B` + `1,944` Extended `C`; `6,054` compounds; `711` cross-container).
     - **MS1 Candidate Pool (`ms1_candidate_pool`):** `5,399` `Grade D` secondary reference features (`11,954` total features / `10,817` compounds / `11,092` spectra).
     - **Level 1 Authentic Standards (`level1_authentic_standards`):** `414` multi-CE (`CID 20/40/60 eV`) PPG, PDMS, and Triton standard spectra, strictly separated from empty-container leachables.
     - **Quarantined Artifacts (`quarantine_artifacts`):** `16` isolated Q-TOF ringing ghosts (`13`) and deuterated SPLASH standards (`3`), excluded from the main libraries (`0` leaks).
   - **Chemical Annotation, Tail Consolidation & Biological Safety (`Schymanski Level 1–5` + 4-Tier Action Labels):**
     - `93.3%` (`663/711`) of cross-container Primary MS2 features and `33.8%` (`2,213/6,555`) of all Primary MS2 features annotated to `Level 1–4`; `100%` of spectra empirically acquired in-house (`0` commercial/NIST spectra redistributed).
     - `v0.3.2` retires `23` verified monotonic post-peak chromatographic tails (tracked in `ref_db/audit/v0_3_2_tail_consolidation.csv`), propagates `23` high-cosine in-DB `Level_2b` compounds (`24` features), and clears `73` false low-CE vs high-CE MS2 conflict flags (`80` spectra; `LCAT_MC_POS_0180` & `0122` restored to `Grade A Core`).
     - **4 Action Tiers:** `WARN_QUANT_INTERFERENCE` (`85` confirmed endogenous lipid/steroid mimics — never auto-delete), `EXCLUDE_CONFIRMED_EXOGENOUS` (`80`, strictly gated to `Level 1/2a`), `EXCLUDE_SOLVENT_BACKGROUND` (`42`), and `EXCLUDE_UNANNOTATED_LEACHABLE` (`10,610`).
     - **Independent Audit (`ALL_PASS`, `0` issues):** `0 / 12,227` (`0.000%` FPR) on confirmed exogenous & solvent tiers across `13,124` open-license experimental biological lipid decoys (RT-free worst case); `0.055%` (`4/7,326` @ `>=85 Da`) / `0.041%` (`3/7,326` @ `>=50 Da`) Pos and `0.000%` Neg on unannotated leachables.

2. **Client-Side Static Web App (`webapp/`, `v0.4.0`):**
   - **Database Explorer:** Filter by container, platform, polarity, quality grade (`A`–`D`), Schymanski level (`1`–`5`), elution profile, action tier, or homologue series, with cross-platform & Level 1 standard spectrum overlays and 2D structures.
   - **Spectrum Search:** Match a single spectrum or batch `.msp`/`.mgf` files in a Web Worker using precursor-excluded cosine (`>=50 Da` / `>=85 Da`) and unweighted entropy similarity.
   - **Table Screening:** Screen MS-DIAL, MZmine, XCMS, or generic CSV/TSV feature tables locally with SPLASH RT calibration, chance-match estimates, 4-tier verdicts, and exportable reports.
   - **Downloads:** Versioned ZIP archives (MSP, MGF, CSV, Parquet, SQLite) with SHA-256 checksums.

---

## Repository Structure

```text
.
├── LICENSE                  # Apache License 2.0
├── README.md                # Project overview
├── ref_db/                  # Released reference database (v0.3.2, public sanitized)
│   ├── README.md            # Detailed schema, policies, and benchmark summary
│   ├── CHANGELOG.md         # SemVer release history (v0.1.0 – v0.4.0 / v0.3.2)
│   ├── lipid_cat_v0.3.2.sqlite
│   ├── web_bundle_v0.3.2.json.gz
│   ├── build_summary_v0.3.2.json
│   ├── tables/              # 8 normalized tables (Parquet + CSV)
│   ├── libraries/           # Core_AHigh, Extended, Level1_Authentic_Standards, Quarantine (MSP/MGF)
│   └── audit/               # Independent audit script, report, JSON metrics, LOPO & tail manifest
├── webapp/                  # React + TypeScript + Vite + Web Worker static web app (v0.4.0)
│   ├── README.md            # Local development, testing, and deployment guide
│   ├── src/                 # UI, worker engine, format parsers, screening & similarity logic
│   ├── scripts/             # Build-time public-asset verification & ZIP packager
│   └── tests/               # Engine, bundle parity, file format, router, and app tests
└── pipeline/                # Reproducible Python data-extraction, annotation, and build pipeline
    ├── README.md            # Pipeline layout and environment requirements
    ├── readers/             # Direct vendor binary readers (Bruker, Agilent, Thermo)
    ├── platform_extractors/ # Per-platform MS1 alignment, lock-mass, RT mapping & MS2 consensus
    ├── annotations/         # Level 1 standards, Tier 2/3 spectral/formula annotation & verification
    ├── build_db/            # SemVer DB builders, self-audits, and web bundle packagers
    └── audit/               # Cross-platform synthesis and validation scripts
```

---

## Quick Start

### Run the Web App Locally

Requires **Node.js 20+** and **Python 3.11+** with `pyarrow` (for packaging local download ZIPs from `ref_db/`):

```bash
python pipeline/build_db/build_public_files.py
cd webapp
npm install
npm run dev      # http://localhost:5178
npm test
npm run build    # Static bundle output in webapp/dist/
```

See [webapp/README.md](webapp/README.md) for deployment headers (`CSP`, gzip) and test details.

### Run Pipeline Scripts

Pipeline scripts resolve repository paths automatically (overridable via `LIPIDCAT_ROOT`). Scripts that directly read raw vendor binaries on Windows use environment variables instead of hardcoded paths:

- `PROTEOWIZARD_DIR`: Directory containing ProteoWizard / Agilent MHDAC / Bruker `baf2sql_c.dll` (auto-detected if `msconvert` is on `PATH`).
- `THERMO_RAWFILEREADER_DIR`: Directory containing `ThermoFisher.CommonCore.Data.dll` and `ThermoFisher.CommonCore.RawFileReader.dll`.

See [pipeline/README.md](pipeline/README.md) and [ref_db/README.md](ref_db/README.md) for full details.

---

## Citation & Reference Method

Reference retention times and initial single-platform seed lists follow:

> Canez, C. R.; Li, L. *Analytical Chemistry* **2024**, *96* (8), 3544–3552.

---

## License

Licensed under the [Apache License, Version 2.0](LICENSE). Third-party frontend font and software licenses are listed in [webapp/public/licenses.txt](webapp/public/licenses.txt).
