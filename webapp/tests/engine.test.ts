import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { peaksOf } from '../src/engine/bundle';
import { lowerBound, type Entry } from '../src/engine/library';
import { calibration, checkAnchors, findAnchors, oddAnchors, rtMap, swappedAnchors } from '../src/engine/rt';
import { counts, readColumns, screen } from '../src/engine/screen';
import { searchOne } from '../src/engine/search';
import { cosine, entropySimilarity, prepare } from '../src/engine/similarity';
import { readMsp, toPeaks } from '../src/engine/spectra-io';
import { parseTable } from '../src/engine/table';
import { ACTION, EVIDENCE, type Pol, type ScreenOptions, type SearchOptions } from '../src/engine/types';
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
        const o: SearchOptions = { ppm: 10, tol: 0.02, minMz: low, scope: 'core', rtTol: null, pol };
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

describe('RT calibration', () => {
  it('interpolates and extrapolates linearly', () => {
    const f = rtMap([1, 2, 4], [10, 20, 60]);
    expect([0, 1, 1.5, 3, 4, 5].map(f)).toEqual([0, 10, 15, 40, 60, 80]);
  });
  it('two standards that elute together do not set the slope at the ends', () => {
    // LPC and LPE 18:1(d7): 0.09 min apart. 0.02 min of noise would turn the slope around.
    const at = (name: string) => db.rtAnchors.findIndex((a) => a.pol === 0 && a.name.startsWith(name));
    const picks = [['LPC', 4.0], ['LPE', 4.02], ['PC', 11.0], ['CE', 20.0]].map(([n, rt]) => ({ anchor: at(n as string), rt: rt as number }));
    const f = calibration(db, picks);
    const lpc = db.rtAnchors[at('LPC')].rt;
    const slope = (db.rtAnchors[at('PC')].rt - lpc) / 7;
    expect(f(1)).toBeCloseTo(lpc - 3 * slope, 9);
    expect(f(4.02)).toBeCloseTo(db.rtAnchors[at('LPE')].rt, 9);
  });

  it('names a standard whose RT does not fit the others', () => {
    for (const pol of [0, 1] as const) {
      const all = db.rtAnchors.map((a, anchor) => ({ a, anchor })).filter(({ a }) => a.pol === pol && a.default);
      // another method: shorter run, slightly curved
      const good = all.map(({ a, anchor }) => ({ anchor, rt: 0.4 + 0.65 * a.rt + 0.004 * a.rt * a.rt }));
      expect(oddAnchors(db, good)).toEqual([]);
      for (const wrong of good) {
        const picks = good.map((p) => (p === wrong ? { ...p, rt: p.rt + 1.4 } : p));
        if (checkAnchors(db, picks)) continue; // the order check reports it
        const odd = oddAnchors(db, picks);
        expect(odd, db.rtAnchors[wrong.anchor].name).toContain(wrong.anchor);
        expect(odd.length).toBeLessThanOrEqual(2);
      }
    }
  });

  it('with few standards it can be one or the other', () => {
    const rts: Record<string, number> = { 'LPC 18:1(d7)': 3.505, 'PC 15:0-18:1(d7)': 10.4, 'TG 15:0-18:1(d7)-15:0': 15.236, 'CE 18:1(d7)': 15.756 };
    const picks = db.rtAnchors.flatMap((a, anchor) => (a.pol === 0 && rts[a.name] ? [{ anchor, rt: rts[a.name] }] : []));
    expect(oddAnchors(db, picks).map((i) => db.rtAnchors[i].name).sort()).toEqual(['LPC 18:1(d7)', 'PC 15:0-18:1(d7)']);
  });

  it('reports bad anchors', () => {
    expect(checkAnchors(db, [{ anchor: 0, rt: 3 }, { anchor: 2, rt: 4 }])).toBe('too-few');
    expect(checkAnchors(db, [{ anchor: 0, rt: 3 }, { anchor: 2, rt: 4 }, { anchor: 4, rt: 3.5 }])).toBe('order');
    expect(checkAnchors(db, [{ anchor: 0, rt: 3 }, { anchor: 2, rt: 4 }, { anchor: 4, rt: 9 }])).toBeNull();
    // the pair in the wrong order is named, in the order of the reference RT
    const picks = [{ anchor: 0, rt: 3 }, { anchor: 2, rt: 4 }, { anchor: 4, rt: 3.5 }];
    const pair = swappedAnchors(db, picks)!.map((i) => [db.rtAnchors[i].rt, picks.find((p) => p.anchor === i)!.rt]);
    expect(pair[0][0]).toBeLessThan(pair[1][0]);
    expect(pair[0][1]).toBeGreaterThanOrEqual(pair[1][1]);
  });
});

const base: Omit<ScreenOptions, 'columns' | 'pol'> = {
  rtUnit: 'min', ppm: 10, rtMode: 'ignore', rtTol: 0.3, anchors: [], containers: 0, strict: false,
};

describe('real serum tables', () => {
  const file = localFile('serum_reference.json');
  const ref = file ? JSON.parse(fs.readFileSync(file, 'utf8')) : null;
  for (const [pol, name] of [[0, 'Pos'], [1, 'Neg']] as const) {
    it.skipIf(!ref)(`${name}: same hits as Python`, async () => {
      const t = parseTable(fs.readFileSync(localFile(`serum_${name.toLowerCase()}.csv`)!, 'utf8'));
      expect(t.columns[t.guess.mz]).toBe('mz');
      expect(t.columns[t.guess.rt]).toBe('rt_min');
      expect(t.rtUnit).toBe('min');
      const o = { ...base, columns: t.guess, pol };
      const cols = readColumns(t, o);
      expect(cols.mz.length).toBe(ref[name].rows);

      // m/z only
      const a = await screen(lib, cols, o);
      expect(a.evidence.filter((e) => e > 0).length).toBe(ref[name].mz);
      expect(counts(a).remove).toBe(0);

      // standards: compare with the calibration made by hand in the pilot
      const cal = ref.calibration as { anchor_type: string; ref_rt_dionex_min: number; obs_rt_colcarlos_min: number }[];
      const splash = cal.filter((c) => c.anchor_type === 'SPLASH_deuterated_standard');
      const picks = splash.map((c) => ({
        anchor: db.rtAnchors.findIndex((x) => x.pol === 0 && Math.abs(x.rt - c.ref_rt_dionex_min) < 0.011),
        rt: c.obs_rt_colcarlos_min,
      }));
      expect(picks.length).toBe(9);
      expect(picks.every((p) => p.anchor >= 0 && db.rtAnchors[p.anchor].default)).toBe(true);
      const worst = (f: (x: number) => number) =>
        Math.max(...Array.from(cols.rt, (x, i) => Math.abs(f(x) - ref[name].rt_cal[i])));
      // same anchor values as the pilot (rounded to 0.01 min): identical map
      expect(worst(rtMap(splash.map((c) => c.obs_rt_colcarlos_min), splash.map((c) => c.ref_rt_dionex_min)))).toBeLessThan(1e-5);
      // unrounded DB values: differs only by that rounding, extrapolated to the run ends
      expect(worst(calibration(db, picks))).toBeLessThan(0.03);

      const b = await screen(lib, cols, { ...o, rtMode: 'calibrate', anchors: picks });
      const hits = b.evidence.filter((e) => e >= EVIDENCE.mzRt).length;
      console.log(name, 'm/z + RT hits', hits, 'Python', ref[name].mz_rt, counts(b), 'chance', b.chance.toFixed(1), 'of', b.unproven, `${b.ms.toFixed(0)} ms`);
      expect(Math.abs(hits - ref[name].mz_rt)).toBeLessThanOrEqual(2);

      const found = findAnchors(db, pol, cols.mz, cols.rt, 10);
      console.log(name, 'auto standards', found.map((p) => `${db.rtAnchors[p.anchor].name} ${p.rt.toFixed(2)}`).join(', '));
    });
  }
});
