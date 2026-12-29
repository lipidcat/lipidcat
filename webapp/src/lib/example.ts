import { peaksOf } from '../engine/bundle';
import { rtMap } from '../engine/rt';
import { ACTION, type Db } from '../engine/types';

const H = 1.00782503207;
const PROTON = 1.00727646688;
const NH4 = 18.03382555;
const mass = (c: number, h: number, n: number, o: number, p: number) =>
  c * 12 + h * H + n * 14.0030740048 + o * 15.99491461956 + p * 30.97376163;

interface LipidClass {
  name: string;
  /** total chain lengths and double bonds */
  chains: number[];
  bonds: number[];
  neutral: (n: number, d: number) => number;
  adduct: string;
  shift: number;
  /** rough RT on the reference method, min */
  rt: (n: number, d: number) => number;
}

const LIPIDS: LipidClass[] = [
  { name: 'LPC', chains: [16, 18, 20], bonds: [0, 1, 2], neutral: (n, d) => mass(n + 8, 2 * n + 18 - 2 * d, 1, 7, 1), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 3.6 + 0.5 * (n - 16) - 0.4 * d },
  { name: 'SM', chains: [32, 34, 36, 40, 42], bonds: [1, 2], neutral: (n, d) => mass(n + 5, 2 * n + 13 - 2 * d, 2, 6, 1), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 11 + 0.6 * (n - 34) - 0.7 * d },
  { name: 'PC', chains: [32, 34, 36, 38, 40], bonds: [0, 1, 2, 3, 4, 5, 6], neutral: (n, d) => mass(n + 8, 2 * n + 16 - 2 * d, 1, 8, 1), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 13.4 + 0.55 * (n - 34) - 0.6 * d },
  { name: 'PE', chains: [34, 36, 38, 40], bonds: [1, 2, 3, 4, 5, 6], neutral: (n, d) => mass(n + 5, 2 * n + 10 - 2 * d, 1, 8, 1), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 13.9 + 0.55 * (n - 34) - 0.6 * d },
  { name: 'Cer', chains: [34, 40, 42], bonds: [1, 2], neutral: (n, d) => mass(n, 2 * n + 1 - 2 * d, 1, 3, 0), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 14 + 0.55 * (n - 34) - 0.6 * d },
  { name: 'DG', chains: [32, 34, 36, 38], bonds: [1, 2, 3, 4], neutral: (n, d) => mass(n + 3, 2 * n + 4 - 2 * d, 0, 5, 0), adduct: '[M+NH4]+', shift: NH4, rt: (n, d) => 15.9 + 0.5 * (n - 34) - 0.6 * d },
  { name: 'TG', chains: [46, 48, 50, 52, 54, 56], bonds: [0, 1, 2, 3, 4, 5, 6], neutral: (n, d) => mass(n + 3, 2 * n + 2 - 2 * d, 0, 6, 0), adduct: '[M+NH4]+', shift: NH4, rt: (n, d) => 21.6 + 0.32 * (n - 50) - 0.4 * d },
  { name: 'CE', chains: [16, 18, 20], bonds: [0, 1, 2, 4], neutral: (n, d) => mass(n + 27, 2 * n + 44 - 2 * d, 0, 2, 0), adduct: '[M+NH4]+', shift: NH4, rt: (n, d) => 22.8 + 0.4 * (n - 18) - 0.4 * d },
];

/** Entries taken from the database, per type */
const QUOTA: [type: number, count: number][] = [
  [ACTION.exogenous, 22],
  [ACTION.unannotated, 60],
  [ACTION.lipid, 14],
  [ACTION.solvent, 4],
];

/**
 * Example feature table: theoretical m/z of common lipids, entries of this database and the
 * SPLASH standards, on a shorter LC method. It contains no measured sample.
 */
export function exampleTable(db: Db): string {
  // repeatable "random" numbers
  let seed = 20261222;
  const random = () => {
    seed = (Math.imul(seed, 1103515245) + 12345) & 0x7fffffff;
    return seed / 0x7fffffff;
  };
  const spread = (w: number) => (random() - 0.5) * 2 * w;

  // reference RT -> RT of a method that takes about 70% of the time
  const faster = rtMap([0, 5, 11, 16, 22, 28], [0.4, 3.6, 7.4, 11.8, 15.7, 19.6]);
  const rows: { mz: number; rt: number; name: string; adduct: string; peaks: string; height: number }[] = [];
  const add = (mz: number, refRt: number, name: string, adduct: string, height: number, peaks = '') =>
    rows.push({ mz: mz * (1 + spread(2.5e-6)), rt: faster(refRt) + spread(0.03), name, adduct, peaks, height });

  for (const a of db.rtAnchors) if (a.pol === 0 && a.default) add(a.mz, a.rt, a.name, a.adduct, 6e5 + 4e5 * random());

  for (const c of LIPIDS) {
    for (const n of c.chains) {
      for (const d of c.bonds) add(c.neutral(n, d) + c.shift, c.rt(n, d), `${c.name} ${n}:${d}`, c.adduct, 10 ** (3.6 + 2.4 * random()));
    }
  }

  const { feat, vocab } = db;
  const pool = feat.id.map((_, f) => f).filter((f) => feat.pol[f] === 0 && feat.grade[f] <= 1 && feat.rt[f] > 1 && feat.rt[f] < 25);
  for (const [type, count] of QUOTA) {
    const some = pool.filter((f) => feat.action[f] === type);
    const every = Math.max(1, Math.floor(some.length / count));
    some
      .filter((_, k) => k % every === 0)
      .slice(0, count)
      .forEach((f, k) => {
        const p = peaksOf(db, 'db', db.specStart[f]);
        // two of three rows have MS/MS
        const peaks = k % 3 === 0 ? '' : Array.from(p.mz, (m, i) => `${m.toFixed(4)}:${p.int[i].toFixed(1)}`).join(' ');
        add(feat.mz[f], feat.rt[f], 'Unknown', vocab.adducts[feat.adduct[f]], 10 ** (3.4 + 2.2 * random()), peaks);
      });
  }

  rows.sort((a, b) => a.rt - b.rt);
  const head = ['Alignment ID', 'Average Rt(min)', 'Average Mz', 'Metabolite name', 'Adduct type', 'MS/MS spectrum', 'Sample 1', 'Sample 2', 'Sample 3'];
  const lines = rows.map((r, i) =>
    [i + 1, r.rt.toFixed(3), r.mz.toFixed(5), r.name, r.adduct, r.peaks, ...[0, 1, 2].map(() => Math.round(r.height * (1 + spread(0.15))))].join('\t'),
  );
  return [head.join('\t'), ...lines].join('\n');
}
