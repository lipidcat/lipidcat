import { MATCH } from '../engine/search';
import type { Db } from '../engine/types';

export const int = (n: number) => n.toLocaleString('en-US');
export const fixed = (n: number, digits: number, empty = '–') => (Number.isFinite(n) ? n.toFixed(digits) : empty);
export const signed = (n: number, digits: number, empty = '–') => {
  if (!Number.isFinite(n)) return empty;
  const v = Math.abs(n).toFixed(digits);
  return Number(v) === 0 ? v : `${n < 0 ? '−' : '+'}${v}`;
};
/** Two digits. A cosine just below the limit is no match, so 0.697 must not read 0.70. */
export const cosineText = (c: number) => (c < MATCH - 1e-7 && c >= MATCH - 0.005 ? (MATCH - 0.01).toFixed(2) : fixed(c, 2));
export const percent = (part: number, whole: number) => {
  const p = whole ? (100 * part) / whole : 0;
  return p > 0 && p < 0.1 ? '< 0.1%' : `${p.toFixed(p < 10 ? 1 : 0)}%`;
};
export const megabytes = (bytes: number) =>
  bytes >= 1e6 ? `${(bytes / 1e6).toFixed(1)} MB` : `${Math.max(1, Math.round(bytes / 1e3))} KB`;
export const plural = (n: number, one: string, many = `${one}s`) => `${int(n)} ${n === 1 ? one : many}`;

export const fold = (fc: number) => (fc >= 1000 ? `${int(Math.round(fc / 100) * 100)}×` : `${fc.toFixed(fc < 10 ? 1 : 0)}×`);

/** Short name of a feature's compound, '' if unknown. */
export const nameOf = (db: Db, feat: number) => db.strings[db.comp.short[db.feat.comp[feat]]];
export const formulaOf = (db: Db, feat: number) => db.strings[db.comp.formula[db.feat.comp[feat]]];

/** C42H63O3P -> parts, digits marked as subscript */
export const formulaParts = (f: string) => f.match(/\d+|[^\d]+/g) ?? [];
