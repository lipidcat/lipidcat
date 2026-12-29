import { peaksOf } from '../engine/bundle';
import { cosine, entropySimilarity, prepare } from '../engine/similarity';
import type { Db, Peaks, Verdict } from '../engine/types';
import { INSTRUMENTS, TIERS, energyLabel } from './labels';
import { setParam } from './router';

const indexes = new WeakMap<Db, Map<string, number>>();

export function featureIndex(db: Db, id: string): number {
  let ix = indexes.get(db);
  if (!ix) indexes.set(db, (ix = new Map(db.feat.id.map((x, i) => [x, i]))));
  return ix.get(id) ?? -1;
}

/** Result of a screened row */
export interface RowResult {
  verdict: Verdict;
  /** index into REASON_TEXT */
  reason: number;
}

/** Entries the drawer steps through with "previous" and "next". */
interface Playlist {
  feats: ArrayLike<number>;
  /** position of the open entry; the same entry can be listed more than once */
  at: number;
  /** the screened row behind each entry, if the list comes from Table Screening */
  rows?: RowResult[];
}
let playlist: Playlist = { feats: [], at: -1 };
export const getPlaylist = () => playlist;

export function openFeature(db: Db, feat: number, list: Playlist = { feats: [], at: -1 }): void {
  playlist = list;
  setParam('feature', db.feat.id[feat]);
}

/** Go to another position of the list. */
export function stepTo(db: Db, at: number): void {
  playlist = { ...playlist, at };
  setParam('feature', db.feat.id[playlist.feats[at]], true);
}

export interface SpectrumRef {
  kind: 'db' | 'std';
  index: number;
}

export const refKey = (r: SpectrumRef) => `${r.kind}:${r.index}`;

/** Spectra of a feature: representative first, then by quality. Low-signal spectra are left out. */
export function spectraOf(db: Db, feat: number): SpectrumRef[] {
  const low = db.vocab.tiers.indexOf('C_LowSignal');
  const out: number[] = [];
  for (let i = db.specStart[feat]; i < db.specStart[feat + 1]; i++) if (db.spec.tier[i] !== low) out.push(i);
  return out
    .sort((a, b) => db.spec.rep[b] - db.spec.rep[a] || db.spec.tier[a] - db.spec.tier[b] || db.spec.inst[a] - db.spec.inst[b])
    .map((index) => ({ kind: 'db', index }));
}

/** Largest RT difference between an entry and its standard, min. Isomers elute further away. */
const SAME_RT = 0.5;

/** Spectra of authentic standards of the same ion at the same RT. */
export function standardsOf(db: Db, feat: number): SpectrumRef[] {
  const formula = db.comp.formula[db.feat.comp[feat]];
  if (!db.strings[formula]) return [];
  const out: SpectrumRef[] = [];
  for (let i = 0; i < db.std.id.length; i++) {
    if (
      db.std.formula[i] === formula && db.std.adduct[i] === db.feat.adduct[feat] && db.std.pol[i] === db.feat.pol[feat] &&
      Math.abs(db.std.rt[i] - db.feat.rt[feat]) <= SAME_RT
    ) out.push({ kind: 'std', index: i });
  }
  return out;
}

const table = (db: Db, r: SpectrumRef) => (r.kind === 'db' ? db.spec : db.std);

export const instrumentOf = (db: Db, r: SpectrumRef) => INSTRUMENTS[db.vocab.instruments[table(db, r).inst[r.index]]];
export const energyOf = (db: Db, r: SpectrumRef) => energyLabel(db.vocab.energies[table(db, r).ce[r.index]]);
export const qualityOf = (db: Db, r: SpectrumRef) => TIERS[db.vocab.tiers[table(db, r).tier[r.index]]];
export const spectrumId = (db: Db, r: SpectrumRef) => table(db, r).id[r.index];
export const precursorOf = (db: Db, r: SpectrumRef) => (r.kind === 'db' ? db.feat.mz[db.spec.feat[r.index]] : db.std.mz[r.index]);
/** Some standards were fragmented from an isotope peak: " · M+1" */
const isotopeOf = (db: Db, r: SpectrumRef) => {
  const m = r.kind === 'std' && /M\+\d/.exec(db.strings[db.std.iso[r.index]]);
  return m ? ` · ${m[0]}` : '';
};
export const spectrumLabel = (db: Db, r: SpectrumRef) =>
  `${r.kind === 'std' ? 'Standard · ' : ''}${instrumentOf(db, r)} · ${energyOf(db, r)}${isotopeOf(db, r)}`;

/** Labels for a list of spectra, by refKey. Equal ones get a number: they come from different runs. */
export function spectrumLabels(db: Db, refs: SpectrumRef[]): Map<string, string> {
  const labels = refs.map((r) => spectrumLabel(db, r));
  return new Map(
    refs.map((r, i) => {
      const same = labels.filter((l) => l === labels[i]).length;
      return [refKey(r), same > 1 ? `${labels[i]} (${labels.slice(0, i + 1).filter((l) => l === labels[i]).length})` : labels[i]];
    }),
  );
}

/** m/z of the peaks that were compared, and of those with a partner */
export interface Compared {
  used: Set<number>;
  matched: Set<number>;
}

export interface Comparison {
  cosine: number;
  entropy: number;
  a: Compared;
  b: Compared;
}

export function compare(a: Peaks, precursorA: number, b: Peaks, precursorB: number, minMz: number, tol = 0.02): Comparison {
  const va = prepare(a, precursorA, minMz);
  const vb = prepare(b, precursorB, minMz);
  const m = cosine(va, vb, tol);
  return {
    cosine: m.score,
    entropy: entropySimilarity(va, vb, m.pairs),
    a: { used: new Set(va?.mz), matched: new Set(m.pairs.map(([i]) => va!.mz[i])) },
    b: { used: new Set(vb?.mz), matched: new Set(m.pairs.map(([, j]) => vb!.mz[j])) },
  };
}

export const peakText = (p: Peaks) => Array.from(p.mz, (m, i) => `${m.toFixed(5)}\t${Number(p.int[i].toPrecision(6))}`).join('\n');
export const peaksFor = (db: Db, r: SpectrumRef) => peaksOf(db, r.kind, r.index);
