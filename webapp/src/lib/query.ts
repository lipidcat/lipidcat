import { GRADE_D, type Db } from '../engine/types';

/** Empty array = any; -1 = any for binary filters */
export interface Filters {
  q: string;
  ppm: number;
  /** selected action indices (empty = all) */
  types: number[];
  /** selected vocab.containers indices (empty = all); -2 = two or more containers */
  containers: number[];
  /** selected vocab.categories indices (empty = all) */
  cats: number[];
  /** selected level indices (empty = all) */
  levels: number[];
  /** selected grade indices (empty = all) */
  grades: number[];
  /** selected vocab.instruments indices (empty = all) */
  platforms: number[];
  pol: number;
  elution: number;
  /** show entries without MS/MS too */
  ms1: boolean;
}

export const NO_FILTERS: Filters = {
  q: '', ppm: 10, types: [], containers: [], cats: [], levels: [], grades: [], platforms: [], pol: -1, elution: -1, ms1: false,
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
  // an exact ID or explicit Grade D filter must include entries without MS/MS
  const ms1 = o.ms1 || o.grades.includes(GRADE_D) || /^LCAT_/i.test(o.q.trim());
  const multiCont = o.containers.includes(-2);
  const contMask = o.containers.reduce((m, i) => (i >= 0 ? m | (1 << i) : m), 0);
  const platMask = o.platforms.reduce((m, i) => (i >= 0 ? m | (1 << i) : m), 0);
  const levelSet = o.levels.length ? new Set(o.levels) : null;
  const gradeSet = o.grades.length ? new Set(o.grades) : null;
  const catSet = o.cats.length ? new Set(o.cats) : null;
  const typeSet = o.types.length ? new Set(o.types) : null;
  const out: number[] = [];
  const perType = db.vocab.actions.map(() => 0);
  for (let f = 0; f < feat.id.length; f++) {
    if (!ms1 && feat.grade[f] === GRADE_D) continue;
    if (o.pol >= 0 && feat.pol[f] !== o.pol) continue;
    if (levelSet && !levelSet.has(feat.level[f])) continue;
    if (gradeSet && !gradeSet.has(feat.grade[f])) continue;
    if (o.elution >= 0 && feat.elution[f] !== o.elution) continue;
    if (catSet && !catSet.has(comp.cat[feat.comp[f]])) continue;
    if (platMask && !(feat.plat[f] & platMask)) continue;
    if (multiCont && !(feat.cont[f] & (feat.cont[f] - 1))) continue;
    if (contMask && !(feat.cont[f] & contMask)) continue;
    if (!match(f)) continue;
    perType[feat.action[f]]++;
    if (!typeSet || typeSet.has(feat.action[f])) out.push(f);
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
