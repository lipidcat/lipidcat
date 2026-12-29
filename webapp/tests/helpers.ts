import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';
import { decodeBundle } from '../src/engine/bundle';
import { Library } from '../src/engine/library';
import { splitFields, splitRecords } from '../src/engine/table';

export const ROOT = path.resolve(import.meta.dirname, '../..');
export const LOCAL = path.resolve(import.meta.dirname, '.local');

export function loadLibrary(): Library {
  const dir = path.join(ROOT, 'ref_db');
  const file = fs.readdirSync(dir).filter((f) => /^web_bundle_v.*\.json\.gz$/.test(f)).sort().at(-1)!;
  return new Library(decodeBundle(JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(dir, file))).toString('utf8'))));
}

export const localFile = (name: string) => {
  const f = path.join(LOCAL, name);
  return fs.existsSync(f) ? f : null;
};

/** Read a CSV table of the DB as objects, with the app's own CSV reader. */
export function readCsv(file: string): Record<string, string>[] {
  const [head, ...rows] = splitRecords(fs.readFileSync(file, 'utf8'), ',');
  const cols = splitFields(head, ',');
  return rows.map((r) => {
    const f = splitFields(r, ',');
    return Object.fromEntries(cols.map((c, i) => [c, f[i]]));
  });
}
