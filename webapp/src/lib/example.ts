import { peaksOf } from '../engine/bundle';
import { prepare } from '../engine/similarity';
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
  /** illustrative RT for the example MS-DIAL table (pass-through only, not used for matching) */
  rt: (n: number, d: number) => number;
}

const LIPIDS: LipidClass[] = [
  { name: 'LPC', chains: [16, 18, 20], bonds: [0, 1, 2], neutral: (n, d) => mass(n + 8, 2 * n + 18 - 2 * d, 1, 7, 1), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 2.9 + 0.35 * (n - 16) - 0.3 * d },
  { name: 'SM', chains: [32, 34, 36, 40, 42], bonds: [1, 2], neutral: (n, d) => mass(n + 5, 2 * n + 13 - 2 * d, 2, 6, 1), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 8.1 + 0.42 * (n - 34) - 0.5 * d },
  { name: 'PC', chains: [32, 34, 36, 38, 40], bonds: [0, 1, 2, 3, 4, 5, 6], neutral: (n, d) => mass(n + 8, 2 * n + 16 - 2 * d, 1, 8, 1), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 9.8 + 0.38 * (n - 34) - 0.4 * d },
  { name: 'PE', chains: [34, 36, 38, 40], bonds: [1, 2, 3, 4, 5, 6], neutral: (n, d) => mass(n + 5, 2 * n + 10 - 2 * d, 1, 8, 1), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 10.1 + 0.38 * (n - 34) - 0.4 * d },
  { name: 'Cer', chains: [34, 40, 42], bonds: [1, 2], neutral: (n, d) => mass(n, 2 * n + 1 - 2 * d, 1, 3, 0), adduct: '[M+H]+', shift: PROTON, rt: (n, d) => 10.2 + 0.38 * (n - 34) - 0.4 * d },
  { name: 'DG', chains: [32, 34, 36, 38], bonds: [1, 2, 3, 4], neutral: (n, d) => mass(n + 3, 2 * n + 4 - 2 * d, 0, 5, 0), adduct: '[M+NH4]+', shift: NH4, rt: (n, d) => 11.5 + 0.35 * (n - 34) - 0.4 * d },
  { name: 'TG', chains: [46, 48, 50, 52, 54, 56], bonds: [0, 1, 2, 3, 4, 5, 6], neutral: (n, d) => mass(n + 3, 2 * n + 2 - 2 * d, 0, 6, 0), adduct: '[M+NH4]+', shift: NH4, rt: (n, d) => 15.5 + 0.22 * (n - 50) - 0.3 * d },
  { name: 'CE', chains: [16, 18, 20], bonds: [0, 1, 2, 4], neutral: (n, d) => mass(n + 27, 2 * n + 44 - 2 * d, 0, 2, 0), adduct: '[M+NH4]+', shift: NH4, rt: (n, d) => 16.4 + 0.28 * (n - 18) - 0.3 * d },
];

/** Entries taken from the database, per type */
const QUOTA: [type: number, count: number][] = [
  [ACTION.exogenous, 22],
  [ACTION.unannotated, 60],
  [ACTION.lipid, 14],
  [ACTION.solvent, 4],
];

/**
 * Example feature table: theoretical m/z of common lipids plus entries of this database
 * (2/3 with MS/MS -> Remove or Flag, 1/3 MS1-only -> Review). Demonstrates RT-free screening.
 */
export function exampleTable(db: Db): string {
  // repeatable "random" numbers
  let seed = 20261222;
  const random = () => {
    seed = (Math.imul(seed, 1103515245) + 12345) & 0x7fffffff;
    return seed / 0x7fffffff;
  };
  const spread = (w: number) => (random() - 0.5) * 2 * w;

  const rows: { mz: number; rt: number; name: string; adduct: string; peaks: string; height: number }[] = [];
  const add = (mz: number, rt: number, name: string, adduct: string, height: number, peaks = '') =>
    rows.push({ mz: mz * (1 + spread(2.5e-6)), rt: Math.max(0.3, rt + spread(0.03)), name, adduct, peaks, height });

  for (const c of LIPIDS) {
    for (const n of c.chains) {
      for (const d of c.bonds) add(c.neutral(n, d) + c.shift, c.rt(n, d), `${c.name} ${n}:${d}`, c.adduct, 10 ** (3.6 + 2.4 * random()));
    }
  }

  const { feat, spec, vocab } = db;
  const low = vocab.tiers.indexOf('C_LowSignal');
  const usableSpec = (f: number) => {
    let best = -1;
    for (let s = db.specStart[f]; s < db.specStart[f + 1]; s++) {
      if (spec.tier[s] === low) continue;
      if (!prepare(peaksOf(db, 'db', s), feat.mz[f], 85)) continue;
      if (spec.rep[s]) return s;
      if (best < 0) best = s;
    }
    return best;
  };

  const pool = feat.id
    .map((_, f) => ({ f, s: feat.pol[f] === 0 && feat.grade[f] <= 1 ? usableSpec(f) : -1 }))
    .filter((x) => x.s >= 0);

  for (const [type, count] of QUOTA) {
    const some = pool.filter((x) => feat.action[x.f] === type);
    const every = Math.max(1, Math.floor(some.length / count));
    some
      .filter((_, k) => k % every === 0)
      .slice(0, count)
      .forEach(({ f, s }, k) => {
        const p = peaksOf(db, 'db', s);
        // two of three rows have MS/MS (Remove / Flag); one of three is MS1-only (Review)
        const peaks = k % 3 === 0 ? '' : Array.from(p.mz, (m, i) => `${m.toFixed(4)}:${p.int[i].toFixed(1)}`).join(' ');
        const rt = Number.isFinite(feat.rt[f]) ? 0.4 + 0.7 * feat.rt[f] : 2 + 16 * random();
        add(feat.mz[f], rt, 'Unknown', vocab.adducts[feat.adduct[f]], 10 ** (3.4 + 2.2 * random()), peaks);
      });
  }

  rows.sort((a, b) => a.rt - b.rt);
  const head = ['Alignment ID', 'Average Rt(min)', 'Average Mz', 'Metabolite name', 'Adduct type', 'MS/MS spectrum', 'Sample 1', 'Sample 2', 'Sample 3'];
  const lines = rows.map((r, i) =>
    [i + 1, r.rt.toFixed(3), r.mz.toFixed(5), r.name, r.adduct, r.peaks, ...[0, 1, 2].map(() => Math.round(r.height * (1 + spread(0.15))))].join('\t'),
  );
  return [head.join('\t'), ...lines].join('\n');
}
