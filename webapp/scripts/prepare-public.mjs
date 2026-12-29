/**
 * Fills webapp/public with the newest release (nothing here goes into Git):
 *   data/web_bundle_vX.Y.Z.json.gz   data for the app
 *   downloads/*.zip                  public copies of the release files, one ZIP each (static hosts limit file size)
 *   data/manifest.json               sizes and checksums shown in the app
 * Runs before `npm run dev` and `npm run build`; does nothing if everything is up to date.
 * Stops if the public copies or the app data do not belong to the present ref_db, or name an internal file.
 */
import { createHash } from 'node:crypto';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import zlib from 'node:zlib';

const SELF = fileURLToPath(import.meta.url);
const APP = path.resolve(path.dirname(SELF), '..');
const REF = path.resolve(APP, '../ref_db');
const PIPELINE = path.resolve(APP, '../pipeline/build_db');
const RELEASE = path.join(APP, 'release'); // ref_db without names of internal files
const DATA = path.join(APP, 'public/data');
const DOWNLOADS = path.join(APP, 'public/downloads');
const MANIFEST = path.join(DATA, 'manifest.json');

const sha256 = (data) => createHash('sha256').update(data).digest('hex');
const readJson = (file) => (fs.existsSync(file) ? JSON.parse(fs.readFileSync(file, 'utf8')) : null);
const stop = (text) => {
  console.error(text);
  process.exit(1);
};
const run = (script) => `In webapp/, run: python ../pipeline/build_db/${script}`;

const files = (dir) =>
  fs
    .readdirSync(path.join(REF, dir), { withFileTypes: true })
    .filter((e) => e.isFile())
    .map((e) => path.posix.join(dir, e.name));
const released = [...files('tables'), ...files('libraries'), ...files('.').filter((f) => /^lipid_cat_v.*\.sqlite$/.test(f))].sort();

/** Same value as fingerprint() in build_public_files.py: release files and cleaning rules. */
function fingerprint() {
  const lines = (data) => Buffer.from(data.toString('latin1').replace(/\r\n/g, '\n'), 'latin1'); // Git may change the line ends
  const rules = path.join(PIPELINE, 'build_public_files.py');
  const total = createHash('sha256');
  for (const file of [...released.map((f) => path.join(REF, f)), rules]) {
    const data = fs.readFileSync(file);
    total.update(`${path.basename(file)} ${sha256(/\.(parquet|sqlite)$/.test(file) ? data : lines(data))}\n`);
  }
  return total.digest('hex');
}

const source = fingerprint();
const check = readJson(path.join(RELEASE, 'check.json'));
if (check?.source !== source) stop(`release/ is missing, not complete, or does not belong to the present ref_db. ${run('build_public_files.py')}`);

const byVersion = (a, b) => a.localeCompare(b, 'en', { numeric: true });
const bundle = files('.').filter((f) => /^web_bundle_v[\d.]+\.json\.gz$/.test(f)).sort(byVersion).at(-1);
if (!bundle) stop(`No app data in ref_db/. ${run('build_web_bundle.py')}`);
const version = bundle.match(/v[\d.]+(?=\.json)/)[0];
const gz = fs.readFileSync(path.join(REF, bundle));
const bundleText = zlib.gunzipSync(gz).toString('utf8');
if (JSON.parse(bundleText).source !== source) stop(`${bundle} does not belong to the present ref_db. ${run('build_web_bundle.py')}`);

/** key used in src/content/downloads.ts -> file */
const sources = new Map();
for (const file of released) {
  const name = path.basename(file);
  const library = `LipidCAT_${version}_`;
  if (file.startsWith('libraries/') && name.startsWith(library)) sources.set(name.slice(library.length), path.join(RELEASE, file));
  else if (file.startsWith('tables/')) sources.set(name, path.join(RELEASE, file));
  else if (name === `lipid_cat_${version}.sqlite`) sources.set('database.sqlite', path.join(RELEASE, file));
}
if (!sources.has('database.sqlite') || ![...sources.keys()].some((key) => key.endsWith('.msp')))
  stop(`ref_db/ has no libraries or no SQLite file of ${version}`);

const signature = sha256([source, sha256(gz), sha256(fs.readFileSync(SELF))].join(' '));
const old = readJson(MANIFEST);
if (old?.signature === signature) {
  const present = [path.join(DATA, old.bundle.file), ...Object.values(old.downloads).map((d) => path.join(DOWNLOADS, d.file))];
  if (present.every((f) => fs.existsSync(f))) {
    console.log(`public/ is up to date (${version})`);
    process.exit(0);
  }
}

/** One-file ZIP archive. The timestamp is fixed, so equal input gives an equal archive. */
function zip(name, data) {
  const packed = zlib.deflateRawSync(data, { level: 9 });
  const crc = zlib.crc32 ? zlib.crc32(data) : crc32(data);
  const file = Buffer.from(name, 'utf8');
  const fields = Buffer.alloc(26);
  fields.writeUInt16LE(20, 0); // version needed
  fields.writeUInt16LE(0x0800, 2); // UTF-8 names
  fields.writeUInt16LE(8, 4); // deflate
  fields.writeUInt16LE(0, 6); // time 00:00
  fields.writeUInt16LE(0x5c21, 8); // date 2026-01-01
  fields.writeUInt32LE(crc >>> 0, 10);
  fields.writeUInt32LE(packed.length, 14);
  fields.writeUInt32LE(data.length, 18);
  fields.writeUInt16LE(file.length, 22);
  fields.writeUInt16LE(0, 24);
  const local = Buffer.concat([Buffer.from('504b0304', 'hex'), fields, file, packed]);
  const tail = Buffer.alloc(14); // comment length, disk, attributes, offset = 0
  const central = Buffer.concat([Buffer.from('504b01021400', 'hex'), fields, tail, file]);
  const end = Buffer.alloc(22);
  end.writeUInt32LE(0x06054b50, 0);
  end.writeUInt16LE(1, 8);
  end.writeUInt16LE(1, 10);
  end.writeUInt32LE(central.length, 12);
  end.writeUInt32LE(local.length, 16);
  return Buffer.concat([local, central, end]);
}

function crc32(buf) {
  let c = ~0;
  for (const b of buf) {
    c ^= b;
    for (let k = 0; k < 8; k++) c = c & 1 ? (c >>> 1) ^ 0xedb88320 : c >>> 1;
  }
  return ~c >>> 0;
}

/** Number of spectra or table rows. null for formats that are not text. */
function countRecords(file, data) {
  const ext = path.extname(file);
  if (ext === '.msp') return (data.toString('utf8').match(/^NAME:/gim) ?? []).length;
  if (ext === '.mgf') return (data.toString('utf8').match(/^BEGIN IONS/gm) ?? []).length;
  if (ext !== '.csv') return null;
  let rows = 0;
  let quoted = false;
  for (const b of data) {
    if (b === 34) quoted = !quoted;
    else if (b === 10 && !quoted) rows++;
  }
  return rows - 1; // header
}

/** Last look before anything can be published. Parquet and SQLite files are checked in build_public_files.py. */
const internal = new RegExp(check.internal, 'i');
for (const name of ['Pos_Std-1_MS1_Full_Rep01_20250101.d', 'notes.xlsx', 'raw_data/run', 'C:\\data'])
  if (!internal.test(name)) stop(`The search for internal names does not work: it misses ${name}`);
function checkNames(where, text) {
  const hit = internal.exec(text);
  if (hit) stop(`${where} names an internal file: ...${text.slice(Math.max(0, hit.index - 60), hit.index + 40)}...`);
}

checkNames(bundle, bundleText);
for (const dir of [DATA, DOWNLOADS]) {
  fs.rmSync(dir, { recursive: true, force: true });
  fs.mkdirSync(dir, { recursive: true });
}
fs.writeFileSync(path.join(DATA, bundle), gz);

const downloads = {};
for (const [key, file] of sources) {
  const data = fs.readFileSync(file);
  if (/\.(csv|msp|mgf)$/.test(file)) checkNames(path.basename(file), data.toString('utf8'));
  const name = path.basename(file).includes(version) ? path.basename(file) : `LipidCAT_${version}_${path.basename(file)}`;
  const archive = zip(name, data);
  fs.writeFileSync(path.join(DOWNLOADS, `${name}.zip`), archive);
  downloads[key] = { file: `${name}.zip`, size: archive.length, raw: data.length, sha256: sha256(archive), records: countRecords(file, data) };
}

fs.writeFileSync(
  MANIFEST,
  JSON.stringify(
    {
      version,
      signature,
      bundle: { file: bundle, size: gz.length, raw: Buffer.byteLength(bundleText), sha256: sha256(gz) },
      downloads,
    },
    null,
    1,
  ),
);
const mb = Object.values(downloads).reduce((s, d) => s + d.size, 0) / 1e6;
console.log(`public/ ready: ${version}, ${sources.size} downloads, ${mb.toFixed(1)} MB`);
