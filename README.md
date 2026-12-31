# Lipid CAT

Open, RT-free LC-HRMS/MS reference database and zero-upload browser web app for laboratory container leachables in lipidomics.

- **Web App (`v0.4.0`):** https://lipidcat.github.io · https://lipidcat.lipidplus.org *(100% client-side, no upload)*
- **Database (`v0.3.2`):** `6,529` primary MS/MS features (`11,926` total), `10,791` compounds, `11,092` empirical spectra, `414` Level 1 standards
- **License:** [Apache 2.0](LICENSE)

## Highlights

| Dimension | Coverage |
|---|---|
| **Containers** | Eppendorf (4 platforms, Pos+Neg), Fisherbrand & Axygen (2 Orbitraps, Pos), Corning Glass (legacy Bruker reference) |
| **Instruments** | Bruker maXis II Q-TOF, Agilent 6546 Q-TOF, Thermo Q Exactive HF, Thermo Orbitrap Exploris 240 (`0` redistributed NIST spectra) |
| **Workflow** | **100% RT-free (`m/z + MS/MS`)** across Database, Spectrum Search, and Table Screening; MS1-only never auto-removes |
| **Safety** | `79` endogenous lipid mimics (`WARN_QUANT_INTERFERENCE`); `0.000%` confirmed-tier FPR on `13,124` external lipid decoys; `0 / 2,226` wrong removals across 6 external studies |

## Structure

```text
.
├── ref_db/       # Released v0.3.2 SQLite, Parquet/CSV, MSP/MGF libraries, web bundle & independent audit
├── webapp/       # Static React + TypeScript + Vite + Web Worker web app (v0.4.0)
├── pipeline/     # Reproducible extraction, annotation, fragment explanation & DB build scripts
└── case_study/   # External public-dataset validation (container_validation/)
```

## Quick Start

```bash
python pipeline/build_db/build_public_files.py
cd webapp && npm install && npm test && npm run dev
```

Details: [ref_db/README.md](ref_db/README.md) · [webapp/README.md](webapp/README.md) · [pipeline/README.md](pipeline/README.md) · [case_study/container_validation/README.md](case_study/container_validation/README.md)

## Citation

> Canez, C. R.; Li, L. *Analytical Chemistry* **2024**, *96* (8), 3544–3552.
