import type { Box } from '../components/ScatterMap';
import { GRADE_D, type Db } from '../engine/types';

/** -1 = any */
export interface Filters {
  q: string;
  ppm: number;
  type: number;
  /** index of vocab.containers; -2 = two or more containers */
  container: number;
  cat: number;
  level: number;
  grade: number;
  platform: number;
  pol: number;
  elution: number;
  /** show entries without MS/MS too */
  ms1: boolean;
  box: Box | null;
}

export const NO_FILTERS: Filters = {
  q: '', ppm: 10, type: -1, container: -1, cat: -1, level: -1, grade: -1, platform: -1, pol: -1, elution: -1, ms1: false, box: null,
};

/** The same search without any filter */
export const searchOnly = (o: Filters): Filters => ({ ...NO_FILTERS, q: o.q, ppm: o.ppm });

export type Query =
  | { kind: 'none' }
  | { kind: 'mz'; mz: number; ppm: number }
  | { kind: 'nominal'; mz: number }
  | { kind: 'id'; id: string }
  | { kind: 'text'; words: string[] };

/** 663.4537 = m/z within ppm; 663 = nominal mass; LCAT_... = ID; anything else = words */
export function parseQuery(q: string, ppm: number): Query {
  const t = q.trim();
  if (!t) return { kind: 'none' };
  if (/^\d{2,4}[.,]\d+$/.test(t)) return { kind: 'mz', mz: Number(t.replace(',', '.')), ppm };
  if (/^\d{2,4}$/.test(t)) return { kind: 'nominal', mz: Number(t) };
  if (/^LCAT_/i.test(t)) return { kind: 'id', id: t.toUpperCase() };
  return { kind: 'text', words: t.toLowerCase().split(/\s+/) };
}

const haystacks = new WeakMap<Db, string[]>();

/** Searchable text per compound: names, formula, class, InChIKey */
function haystack(db: Db): string[] {
  let h = haystacks.get(db);
  if (!h) {
    const { comp, strings, structures, vocab } = db;
    h = comp.id.map((_, c) => {
      const s = comp.structure[c];
      return [strings[comp.name[c]], strings[comp.short[c]], strings[comp.formula[c]], vocab.categories[comp.cat[c]].label, s >= 0 ? structures.inchikey[s] : '']
        .join(' ')
        .toLowerCase();
    });
    haystacks.set(db, h);
  }
  return h;
}

function matcher(db: Db, query: Query): (f: number) => boolean {
  const { feat, comp } = db;
  switch (query.kind) {
    case 'none':
      return () => true;
    case 'mz': {
      const d = query.mz * query.ppm * 1e-6;
      return (f) => Math.abs(feat.mz[f] - query.mz) <= d;
    }
    case 'nominal':
      return (f) => Math.abs(feat.mz[f] - query.mz) <= 0.5 || Math.floor(feat.mz[f]) === query.mz;
    case 'id': {
      const spec = db.spec.id.indexOf(query.id);
      const owner = spec >= 0 ? db.spec.feat[spec] : -1;
      return (f) => f === owner || feat.id[f].startsWith(query.id) || comp.id[feat.comp[f]].startsWith(query.id);
    }
    case 'text': {
      const h = haystack(db);
      const hit = new Uint8Array(h.length);
      h.forEach((t, c) => {
        if (query.words.every((w) => t.includes(w))) hit[c] = 1;
      });
      return (f) => hit[feat.comp[f]] === 1;
    }
  }
}

/** Features that pass all filters except the type, plus the count per type. */
export function filterFeatures(db: Db, o: Filters): { rows: Uint32Array; perType: number[] } {
  const { feat, comp } = db;
  const match = matcher(db, parseQuery(o.q, o.ppm));
  // an exact ID must be found even if it has no MS/MS
  const ms1 = o.ms1 || o.grade === GRADE_D || /^LCAT_/i.test(o.q.trim());
  const out: number[] = [];
  const perType = db.vocab.actions.map(() => 0);
  for (let f = 0; f < feat.id.length; f++) {
    if (!ms1 && feat.grade[f] === GRADE_D) continue;
    if (o.pol >= 0 && feat.pol[f] !== o.pol) continue;
    if (o.level >= 0 && feat.level[f] !== o.level) continue;
    if (o.grade >= 0 && feat.grade[f] !== o.grade) continue;
    if (o.elution >= 0 && feat.elution[f] !== o.elution) continue;
    if (o.cat >= 0 && comp.cat[feat.comp[f]] !== o.cat) continue;
    if (o.platform >= 0 && !(feat.plat[f] & (1 << o.platform))) continue;
    if (o.container >= 0 && !(feat.cont[f] & (1 << o.container))) continue;
    if (o.container === -2 && !(feat.cont[f] & (feat.cont[f] - 1))) continue;
    if (!match(f)) continue;
    if (o.box && !(feat.rt[f] >= o.box.x[0] && feat.rt[f] <= o.box.x[1] && feat.mz[f] >= o.box.y[0] && feat.mz[f] <= o.box.y[1])) continue;
    perType[feat.action[f]]++;
    if (o.type < 0 || feat.action[f] === o.type) out.push(f);
  }
  return { rows: Uint32Array.from(out), perType };
}

export type SortKey = 'best' | 'name' | 'formula' | 'mz' | 'rt' | 'type' | 'level' | 'grade' | 'containers' | 'spectra';
export interface Sort {
  key: SortKey;
  desc: boolean;
}

export const bits = (m: number) => {
  let n = 0;
  for (let v = m; v; v &= v - 1) n++;
  return n;
};

const TYPE_RANK = [0, 3, 2, 1];

/** "best" = closest m/z for an m/z search, otherwise best annotation first. */
export function sortFeatures(db: Db, rows: Uint32Array, sort: Sort, query: Query): Uint32Array {
  const { feat, comp, strings } = db;
  const name = (f: number) => strings[comp.short[feat.comp[f]]];
  const text = (get: (f: number) => string) => (a: number, b: number) => {
    const x = get(a);
    const y = get(b);
    // empty names go last in both directions
    if (!x || !y) return (x ? 0 : 1) - (y ? 0 : 1) || a - b;
    return dir * x.localeCompare(y, 'en', { numeric: true, sensitivity: 'base' }) || feat.mz[a] - feat.mz[b];
  };
  const number = (get: (f: number) => number) => (a: number, b: number) => dir * (get(a) - get(b)) || feat.mz[a] - feat.mz[b];
  const dir = sort.desc ? -1 : 1;
  const order: Record<SortKey, (a: number, b: number) => number> = {
    best:
      query.kind === 'mz'
        ? (a, b) => Math.abs(feat.mz[a] - query.mz) - Math.abs(feat.mz[b] - query.mz) || a - b
        : (a, b) =>
            feat.level[a] - feat.level[b] ||
            TYPE_RANK[feat.action[a]] - TYPE_RANK[feat.action[b]] ||
            feat.grade[a] - feat.grade[b] ||
            feat.mz[a] - feat.mz[b],
    name: text(name),
    formula: text((f) => strings[comp.formula[feat.comp[f]]]),
    mz: number((f) => feat.mz[f]),
    rt: number((f) => feat.rt[f]),
    type: number((f) => TYPE_RANK[feat.action[f]]),
    level: number((f) => feat.level[f]),
    grade: number((f) => feat.grade[f]),
    containers: number((f) => bits(feat.cont[f])),
    spectra: number((f) => db.specStart[f + 1] - db.specStart[f]),
  };
  return rows.slice().sort(order[sort.key]);
}
