import { peaksOf } from './bundle';
import { prepare, type Vec } from './similarity';
import type { Db, Pol } from './types';

/** First index with values[i] >= x (values sorted ascending). */
export function lowerBound(values: ArrayLike<number>, x: number): number {
  let lo = 0;
  let hi = values.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (values[mid] < x) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

/** One searchable reference spectrum. */
export interface Entry {
  kind: 'db' | 'std';
  /** index into db.spec / db.std */
  index: number;
  feat: number;
  /** reference precursor m/z */
  mz: number;
  rt: number;
  core: boolean;
}

/** Features sorted by m/z, per polarity. */
export interface FeatureIndex {
  mz: Float64Array;
  feat: Uint32Array;
}

/** Fast lookups over the DB. Vectors are prepared on first use and cached. */
export class Library {
  readonly features: [FeatureIndex, FeatureIndex];
  private readonly entries: [Entry[], Entry[]];
  private readonly entryMz: [Float64Array, Float64Array];
  private readonly cache = new Map<string, Vec | null>();

  constructor(readonly db: Db) {
    this.features = [this.featureIndex(0), this.featureIndex(1)];
    this.entries = [this.spectra(0), this.spectra(1)];
    this.entryMz = [
      Float64Array.from(this.entries[0], (e) => e.mz),
      Float64Array.from(this.entries[1], (e) => e.mz),
    ];
  }

  private featureIndex(pol: Pol): FeatureIndex {
    const { feat } = this.db;
    const ids = feat.id.map((_, i) => i).filter((i) => feat.pol[i] === pol);
    ids.sort((a, b) => feat.mz[a] - feat.mz[b] || a - b);
    return { mz: Float64Array.from(ids, (i) => feat.mz[i]), feat: Uint32Array.from(ids) };
  }

  private spectra(pol: Pol): Entry[] {
    const { spec, feat, std, vocab } = this.db;
    const low = vocab.tiers.indexOf('C_LowSignal');
    const out: Entry[] = [];
    for (let i = 0; i < spec.id.length; i++) {
      const f = spec.feat[i];
      if (feat.pol[f] !== pol || spec.tier[i] === low) continue;
      out.push({ kind: 'db', index: i, feat: f, mz: feat.mz[f], rt: spec.rt[i], core: spec.core[i] === 1 });
    }
    for (let i = 0; i < std.id.length; i++) {
      if (std.pol[i] !== pol || std.tier[i] === low) continue;
      out.push({ kind: 'std', index: i, feat: -1, mz: std.mz[i], rt: std.rt[i], core: true });
    }
    return out.sort((a, b) => a.mz - b.mz || a.index - b.index);
  }

  /** Reference spectra whose precursor lies within the window around `mz` (window relative to the query). */
  near(pol: Pol, mz: number, ppm: number): Entry[] {
    const d = mz * ppm * 1e-6;
    const mzs = this.entryMz[pol];
    const out: Entry[] = [];
    for (let i = lowerBound(mzs, mz - d); i < mzs.length && mzs[i] <= mz + d; i++) out.push(this.entries[pol][i]);
    return out;
  }

  vector(e: Entry, minMz: number): Vec | null {
    const key = `${e.kind}${e.index}:${minMz}`;
    let v = this.cache.get(key);
    if (v === undefined) {
      v = prepare(peaksOf(this.db, e.kind, e.index), e.mz, minMz);
      this.cache.set(key, v);
    }
    return v;
  }

  /** Searchable (non-noise) spectra of one feature. */
  spectraOf(feat: number): Entry[] {
    const { spec, specStart, vocab, feat: f } = this.db;
    const low = vocab.tiers.indexOf('C_LowSignal');
    const out: Entry[] = [];
    for (let i = specStart[feat]; i < specStart[feat + 1]; i++) {
      if (spec.tier[i] === low) continue;
      out.push({ kind: 'db', index: i, feat, mz: f.mz[feat], rt: spec.rt[i], core: spec.core[i] === 1 });
    }
    return out;
  }
}
