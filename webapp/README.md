# Lipid CAT web app

Find container contaminants in lipidomics data. Everything runs in the browser: no server, no login, no upload.

| Page | Use |
|---|---|
| Database | Search and filter the entries, compare spectra, export |
| Spectrum Search | Match one spectrum, or an MGF / MSP file |
| Table Screening | Clean a feature table (MS-DIAL, MZmine, XCMS, ...) |
| Downloads | Libraries and tables of the current release |

## Run

Node.js 20 or later. For the public copies: Python 3.11 with `pyarrow` (see `../pipeline/README.md`).

```bash
python ../pipeline/build_db/build_public_files.py   # public copies of the release files, in release/
npm install
npm run dev        # http://localhost:5178
npm test
npm run build      # result in dist/
npm run preview    # http://localhost:4178
```

## Deploy

Live: https://lipidcat.github.io (GitHub Pages) and https://lipidcat.lipidplus.org (own server).

`dist/` is a static site. Copy its content to any folder of a web server, for example `/lipidcat/`. No server program, no database.

- Turn on gzip for `.js` and `.css` (nginx: `gzip_types text/css application/javascript;`).
- The page itself only allows connections to its own server (`CSP` in `vite.config.ts`). Send the same text as the HTTP header `Content-Security-Policy`, and the rule also covers the web worker.

## Change

| What | Where |
|---|---|
| Logo & brand SVGs | `Logo` in `src/components/Icon.tsx`, `public/brand/*.svg`, and `public/favicon.svg` |
| Colours, fonts, sizes | `src/styles/tokens.css` |
| Words shown in the app | `src/lib/labels.ts` |
| Short names and classes of compounds | `../pipeline/build_db/web_labels.py` |
| Download list, release notes | `src/content/` |

## New database version

1. Put the new release into `ref_db/` and take the files of the old one out. The version comes from `build_summary_<version>.json`.
2. Add a line to `src/content/releases.ts`.
3. Build:

```bash
python pipeline/build_db/build_public_files.py # webapp/release/: the release without names of internal files
python pipeline/build_db/build_web_bundle.py   # ref_db/web_bundle_<version>.json.gz (needs processed_data/)
cd webapp && npm test && npm run build
```

`npm run dev` and `npm run build` copy both to `public/`. They stop if a part is missing or was made from other files, or if a text names an internal file.

In the public repository, `ref_db/` is already sanitized with anonymized run codes (`STD_RUN_01`, ...), so `build_public_files.py` and `npm run build` work directly on a fresh clone without the internal `public_run_codes.tsv` map (which is gitignored and only kept locally when rebuilding from raw vendor files).

## Rules

Spectra: cosine as in the published benchmark (`ref_db/audit`), fragment tolerance 0.02 Da, precursor region left out. A match needs a cosine of 0.70 or more.

Tables:

| Evidence | Result |
|---|---|
| MS/MS, or m/z + RT | Remove |
| The same, but the entry is also a natural lipid | Keep & flag |
| m/z only, entry without usable MS/MS, MS/MS disagrees, or you already named the row | Review |
| No match | Keep |

RT is converted to the reference method (Canez & Li, Anal. Chem. 2024, 96, 3544) with SPLASH standards. The result page states how many matches may be chance.

One polarity per run. If a table has ions of both polarities, the rows of the other one are left out and counted.

## Folders

```text
src/engine      calculations, run in a web worker, no user interface
src/components  shared interface parts
src/pages       one file per page
src/lib         formats, words, search, routing
tests           engine, file formats, data bundle, app logic
```

`tests/.local/` holds private test data. It is not in Git. Tests that need it are skipped without it; `tests/make_reference.py` creates the reference values.
