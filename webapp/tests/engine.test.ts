import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { peaksOf } from '../src/engine/bundle';
import { lowerBound, type Entry } from '../src/engine/library';
import { counts, readColumns, screen } from '../src/engine/screen';
import { searchOne } from '../src/engine/search';
import { cosine, entropySimilarity, prepare } from '../src/engine/similarity';
import { readMsp, toPeaks } from '../src/engine/spectra-io';
import { parseTable } from '../src/engine/table';
import { ACTION, type Pol, type ScreenOptions, type SearchOptions } from '../src/engine/types';
import { loadLibrary, localFile, readCsv, ROOT } from './helpers';

const lib = loadLibrary();
const { db } = lib;
const audits = path.join(ROOT, 'ref_db/audit', db.version.replaceAll('.', '_'));
const specIx = new Map(db.spec.id.map((id, i) => [id, i]));
const vec = (id: string, low: number) => {
  const i = specIx.get(id)!;
  return prepare(peaksOf(db, 'db', i), db.feat.mz[db.spec.feat[i]], low);
};

describe('similarity', () => {
  const ref = localFile('cosine_reference.json');
  it.skipIf(!ref)('cosine equals the Python audit code on 3,000 pairs', () => {
    const rows = JSON.parse(fs.readFileSync(ref!, 'utf8')) as [string, string, number, number][];
    let worst = 0;
    for (const [a, b, c50, c85] of rows) {
      worst = Math.max(worst, Math.abs(cosine(vec(a, 50), vec(b, 50)).score - c50));
      worst = Math.max(worst, Math.abs(cosine(vec(a, 85), vec(b, 85)).score - c85));
    }
    expect(rows.length).toBe(3000);
    expect(worst).toBeLessThan(1e-9);
  });

  it('entropy similarity: identical = 1, disjoint = 0, known value in between', () => {
    const p = (f: number[]) => prepare(toPeaks(f), 1000, 50);
    const a = p([100, 1, 200, 1]);
    const b = p([100, 1, 300, 1]);
    const s = (x: typeof a, y: typeof a) => entropySimilarity(x, y, cosine(x, y).pairs);
    expect(s(a, a)).toBeCloseTo(1, 12);
    expect(s(a, p([400, 1]))).toBe(0);
    // S_A = S_B = ln2; S_AB = 1.5 ln2 -> 1 - (3 - 2) ln2 / ln4 = 0.5
    expect(s(a, b)).toBeCloseTo(0.5, 12);
  });

  it('drops the precursor region and low fragments', () => {
    const v = prepare(toPeaks([60, 5, 90, 10, 499.4, 7, 499.6, 99, 502.4, 99, 502.6, 3]), 500, 85)!;
    expect([...v.mz]).toEqual([90, 499.4, 502.6]);
    expect(prepare(toPeaks([500, 100]), 500, 50)).toBeNull();
  });
});

describe('published benchmark is reproduced', () => {
  /** Leave-one-platform-out, same rules as run_lopo_subset() in the release audit */
  function lopo(pol: Pol, held: number) {
    const all: Entry[] = [];
    // Core order = order of the MSP file, which decides which spectrum becomes the query
    const msp = fs.readFileSync(
      path.join(ROOT, `ref_db/libraries/LipidCAT_${db.version}_${pol === 0 ? 'Pos' : 'Neg'}_Core_AHigh.msp`),
      'utf8',
    );
    for (const m of msp.matchAll(/LCAT_SPEC=([^;\s]+)/g)) {
      const i = specIx.get(m[1])!;
      const f = db.spec.feat[i];
      all.push({ kind: 'db', index: i, feat: f, mz: db.feat.mz[f], rt: db.spec.rt[i], core: true });
    }
    const is40 = (i: number) => /CID40|35-40-45|30-40-50|30-35-40-45-50/.test(db.vocab.energies[db.spec.ce[i]]);
    const refs = all.filter((e) => db.spec.inst[e.index] !== held).sort((a, b) => a.mz - b.mz);
    const refFeats = new Set(refs.map((e) => e.feat));
    const queries = new Map<number, Entry>();
    for (const want of [true, false])
      for (const e of all)
        if (db.spec.inst[e.index] === held && is40(e.index) === want && refFeats.has(e.feat) && !queries.has(e.feat))
          queries.set(e.feat, e);
    const mzs = refs.map((e) => e.mz);
    let any = 0;
    let p50 = 0;
    let p85 = 0;
    for (const q of queries.values()) {
      const mz = db.spec.obs[q.index];
      const d = mz * 10e-6;
      const top = { 50: { c: -1, f: '' }, 85: { c: -1, f: '' } };
      for (let k = lowerBound(mzs, mz - d); k < mzs.length && mzs[k] <= mz + d; k++) {
        const r = refs[k];
        if (!(Math.abs(r.rt - q.rt) <= 0.3)) continue;
        for (const low of [50, 85] as const) {
          const c = cosine(lib.vector(q, low), lib.vector(r, low)).score;
          const f = db.feat.id[r.feat];
          if (c > top[low].c || (c === top[low].c && f > top[low].f)) top[low] = { c, f };
        }
      }
      const id = db.feat.id[q.feat];
      if (top[85].f === id) any++;
      if (top[50].f === id && top[50].c >= 0.7) p50++;
      if (top[85].f === id && top[85].c >= 0.7) p85++;
    }
    return { n: queries.size, any, p50, p85 };
  }

  it('leave-one-platform-out numbers match the published table', () => {
    const rows = readCsv(`${audits}_lopo_benchmark.csv`).filter((r) => r.subset === 'ALL_4_CONTAINERS');
    expect(rows.length).toBeGreaterThan(4);
    for (const r of rows) {
      const got = lopo(r.polarity === 'Pos' ? 0 : 1, db.vocab.instruments.indexOf(r.held_out_platform));
      const pct = (x: number) => Math.round((x / got.n) * 1000) / 10;
      expect(got.n).toBe(Number(r.n_queries));
      expect(Math.abs(pct(got.any) - Number(r.top1_ge85_any_pct))).toBeLessThanOrEqual(0.11);
      expect(Math.abs(pct(got.p50) - Number(r.top1_ge50_cos070_pct))).toBeLessThanOrEqual(0.11);
      expect(Math.abs(pct(got.p85) - Number(r.top1_ge85_cos070_pct))).toBeLessThanOrEqual(0.11);
    }
  });

  const audit = JSON.parse(fs.readFileSync(`${audits}_audit_results.json`, 'utf8'));
  it.skipIf(!localFile('decoys_pos.msp'))('biological lipids are not mistaken for contaminants', () => {
    const want = JSON.stringify(audit);
    expect(want).toContain('non_mimic_excl_fp_ge85_070');
    for (const [pol, file, fp50, fp85] of [[0, 'decoys_pos.msp', 3, 4], [1, 'decoys_neg.msp', 0, 0]] as const) {
      const text = fs.readFileSync(localFile(file)!, 'utf8');
      const mimic = [...text.matchAll(/MIMIC_CLASS=(True|False)/g)].map((m) => m[1] === 'True');
      const { spectra } = readMsp(text);
      expect(spectra.length).toBe(mimic.length);
      const seen = { 50: 0, 85: 0 };
      const removed = { 50: 0, 85: 0 };
      const severe: string[] = [];
      for (const low of [50, 85] as const) {
        const o: SearchOptions = { ppm: 10, tol: 0.02, minMz: low, scope: 'core', pol };
        spectra.forEach((q, i) => {
          if (mimic[i]) return;
          const r = searchOne(lib, { ...q, pol }, o);
          const best = r.hits.find((h) => h.kind === 'db' && db.feat.action[h.feat] !== ACTION.lipid);
          if (best && best.cosine >= 0.7) {
            seen[low]++;
            if (db.feat.action[best.feat] !== ACTION.unannotated) severe.push(q.title);
          }
          if (r.verdict === 'remove') removed[low]++;
        });
      }
      console.log(file, 'false hits', seen, 'web verdict "remove"', removed, 'of', mimic.filter((m) => !m).length);
      expect(seen).toEqual({ 50: fp50, 85: fp85 });
      expect(severe).toEqual([]);
      expect(removed[50]).toBeLessThanOrEqual(fp50);
      expect(removed[85]).toBeLessThanOrEqual(fp85);
    }
  });
});

describe('RT-free spectrum search', () => {
  it('matches strictly by precursor m/z and MS/MS regardless of query RT', () => {
    const f = db.feat.id.findIndex(
      (_, i) =>
        db.strings[db.comp.short[db.feat.comp[i]]] === 'Irgafos 168' &&
        db.feat.pol[i] === 0 &&
        db.vocab.adducts[db.feat.adduct[i]] === '[M+H]+',
    );
    expect(f).toBeGreaterThanOrEqual(0);
    const s = db.specStart[f];
    const peaks = peaksOf(db, 'db', s);
    const o: SearchOptions = { ppm: 10, tol: 0.02, minMz: 50, scope: 'extended', pol: 0 };
    const noRt = searchOne(lib, { title: 'no-rt', mz: db.spec.obs[s], pol: 0, rt: null, peaks }, o);
    const farRt = searchOne(lib, { title: 'far-rt', mz: db.spec.obs[s], pol: 0, rt: 99.9, peaks }, o);
    expect(noRt.verdict).toBe('remove');
    expect(farRt).toEqual(noRt);
    expect(noRt.hits[0].feat).toBe(f);
    expect(noRt.hits[0].cosine).toBeCloseTo(1, 6);
    expect('dRt' in noRt.hits[0]).toBe(false);
  });
});

const base: Omit<ScreenOptions, 'columns' | 'pol'> = { ppm: 10, containers: 0 };

describe('real serum tables', () => {
  const file = localFile('serum_reference.json');
  const ref = file ? JSON.parse(fs.readFileSync(file, 'utf8')) : null;
  for (const [pol, name] of [[0, 'Pos'], [1, 'Neg']] as const) {
    it.skipIf(!ref)(`${name}: RT-free m/z-only screening never removes without MS/MS`, async () => {
      const t = parseTable(fs.readFileSync(localFile(`serum_${name.toLowerCase()}.csv`)!, 'utf8'));
      expect(t.columns[t.guess.mz]).toBe('mz');
      const o = { ...base, columns: t.guess, pol };
      const cols = readColumns(t, o);
      expect(cols.mz.length).toBe(ref[name].rows);

      const a = await screen(lib, cols, o);
      expect(a.evidence.filter((e) => e > 0).length).toBe(ref[name].mz);
      expect(counts(a).remove).toBe(0);
      expect(a.chance).toBeGreaterThanOrEqual(0);
      expect(a.chance).toBeLessThanOrEqual(a.unproven);
    });
  }
});
