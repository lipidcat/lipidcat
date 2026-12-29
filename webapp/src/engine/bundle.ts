import type { Db, Pol } from './types';

type Ints = (number | null)[];

/** Integers from the bundle -> floats. Missing values become NaN. */
function scale(col: Ints, factor: number): Float64Array {
  const out = new Float64Array(col.length);
  for (let i = 0; i < col.length; i++) {
    const v = col[i];
    out[i] = v === null ? NaN : v / factor;
  }
  return out;
}

function decodeU32(b64: string, count: number, factor: number): Float64Array {
  const bin = atob(b64);
  if (bin.length !== count * 4) throw new Error('Damaged data file (peak block)');
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  const view = new DataView(bytes.buffer);
  const out = new Float64Array(count);
  for (let i = 0; i < count; i++) out[i] = view.getUint32(i * 4, true) / factor;
  return out;
}

/** Row offsets for a column that is sorted by its group index. */
function offsets(groups: ArrayLike<number>, nGroups: number): Uint32Array {
  const start = new Uint32Array(nGroups + 1);
  for (let i = 0; i < groups.length; i++) start[groups[i] + 1]++;
  for (let g = 0; g < nGroups; g++) start[g + 1] += start[g];
  return start;
}

/* eslint-disable @typescript-eslint/no-explicit-any */
export function decodeBundle(raw: any): Db {
  if (raw?.schema !== 1) throw new Error('Unknown data file format');
  const f = raw.features;
  const s = raw.spectra;
  const t = raw.standards;
  const nFeat = f.id.length;
  const nComp = raw.compounds.id.length;

  const lengths: number[] = [...s.n, ...t.n];
  const peakStart = new Uint32Array(lengths.length + 1);
  for (let i = 0; i < lengths.length; i++) peakStart[i + 1] = peakStart[i] + lengths[i];
  if (peakStart[lengths.length] !== raw.peaks.count) throw new Error('Damaged data file (peak count)');

  const compStart = offsets(f.comp, nComp);
  const compFeat = new Uint32Array(nFeat);
  const fill = compStart.slice();
  for (let i = 0; i < nFeat; i++) compFeat[fill[f.comp[i]]++] = i;

  return {
    version: raw.version,
    counts: raw.counts,
    vocab: raw.vocab,
    strings: raw.strings,
    structures: raw.structures,
    comp: raw.compounds,
    feat: {
      ...f,
      pol: f.pol as Pol[],
      mz: scale(f.mz, 1e5),
      rt: scale(f.rt, 1e3),
      rtB: scale(f.rtB, 1e3),
      rtQ: scale(f.rtQ, 1e3),
      rtA: scale(f.rtA, 1e3),
      rtE: scale(f.rtE, 1e3),
    },
    evid: { ...raw.evidence, fc: scale(raw.evidence.fc, 1e2) },
    spec: {
      ...s,
      obs: scale(s.obs, 1e5),
      rtObs: scale(s.rtObs, 1e3),
      rt: scale(s.rt, 1e3),
      purity: scale(s.purity, 1e3),
      snr: scale(s.snr, 10),
      xcos: scale(s.xcos, 1e3),
    },
    std: {
      ...t,
      mz: scale(t.mz, 1e5),
      obs: scale(t.obs, 1e5),
      rtObs: scale(t.rtObs, 1e3),
      rt: scale(t.rt, 1e3),
      purity: scale(t.purity, 1e3),
      snr: scale(t.snr, 10),
    },
    peakMz: decodeU32(raw.peaks.mz, raw.peaks.count, 1e5),
    peakInt: decodeU32(raw.peaks.intensity, raw.peaks.count, 1e3),
    peakStart,
    specStart: offsets(s.feat, nFeat),
    evidStart: offsets(raw.evidence.feat, nFeat),
    compStart,
    compFeat,
    quarantine: raw.quarantine,
    rtAnchors: raw.rtAnchors,
    rtMaps: raw.rtMaps,
  };
}

/** Peaks of spectrum `i`; standards follow the DB spectra. */
export function peaksOf(db: Db, kind: 'db' | 'std', i: number) {
  const k = kind === 'db' ? i : db.spec.id.length + i;
  const a = db.peakStart[k];
  const b = db.peakStart[k + 1];
  return { mz: db.peakMz.subarray(a, b), int: db.peakInt.subarray(a, b) };
}
