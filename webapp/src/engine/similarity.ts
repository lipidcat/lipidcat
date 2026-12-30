import type { Peaks } from './types';

/**
 * Spectrum similarity. `prepare` + `cosine` are a 1:1 port of `prep_vec` + `fast_cos`
 * in ref_db/audit/audit_v0_3_2.py, so web scores equal the published benchmark scores.
 */
export interface Vec {
  mz: Float64Array;
  /** L2-normalised intensity */
  y: Float64Array;
}

export interface Match {
  score: number;
  /** matched peak pairs: indices into a and b */
  pairs: [number, number][];
}

/** Drop fragments below `minMz` and around the precursor (-0.5 .. +2.5 Da), then normalise. */
export function prepare(p: Peaks, precursor: number, minMz: number): Vec | null {
  const n = p.mz.length;
  const keep: number[] = [];
  let max = 0;
  let sorted = true;
  for (let i = 0; i < n; i++) {
    const m = p.mz[i];
    const d = m - precursor;
    if (!(m >= minMz) || !(d < -0.5 || d > 2.5)) continue;
    if (keep.length && m < p.mz[keep[keep.length - 1]]) sorted = false;
    keep.push(i);
    if (p.int[i] > max) max = p.int[i];
  }
  if (!keep.length || max <= 0) return null;
  if (!sorted) keep.sort((a, b) => p.mz[a] - p.mz[b]);
  const mz = new Float64Array(keep.length);
  const y = new Float64Array(keep.length);
  let ss = 0;
  for (let k = 0; k < keep.length; k++) {
    mz[k] = p.mz[keep[k]];
    const v = p.int[keep[k]] / max;
    y[k] = v;
    ss += v * v;
  }
  const norm = Math.sqrt(ss);
  if (!(norm > 0)) return null;
  for (let k = 0; k < y.length; k++) y[k] /= norm;
  return { mz, y };
}

/** Greedy 1:1 peak matching: strongest product first. */
function greedy(a: Vec, b: Vec, tol: number): [number, number, number][] {
  const na = a.mz.length;
  const nb = b.mz.length;
  const all: [number, number, number][] = [];
  let j0 = 0;
  for (let i = 0; i < na; i++) {
    const x = a.mz[i];
    while (j0 < nb && b.mz[j0] < x - tol) j0++;
    for (let j = j0; j < nb && b.mz[j] <= x + tol; j++) all.push([a.y[i] * b.y[j], i, j]);
  }
  // same order as Python's reverse tuple sort
  all.sort((p, q) => q[0] - p[0] || q[1] - p[1] || q[2] - p[2]);
  const usedA = new Uint8Array(na);
  const usedB = new Uint8Array(nb);
  return all.filter(([, i, j]) => {
    if (usedA[i] || usedB[j]) return false;
    usedA[i] = 1;
    usedB[j] = 1;
    return true;
  });
}

export function cosine(a: Vec | null, b: Vec | null, tol = 0.02): Match {
  if (!a || !b) return { score: 0, pairs: [] };
  const m = greedy(a, b, tol);
  let dot = 0;
  for (const [p] of m) dot += p;
  return { score: Math.min(1, dot), pairs: m.map(([, i, j]) => [i, j]) };
}

/**
 * Unweighted spectral entropy similarity (Li et al. 2021, without intensity weighting):
 * 1 - (2 S_AB - S_A - S_B) / ln 4, with both spectra summing to 1.
 */
export function entropySimilarity(a: Vec | null, b: Vec | null, pairs: [number, number][]): number {
  if (!a || !b || !pairs.length) return 0;
  const pa = toProbability(a.y);
  const pb = toProbability(b.y);
  // only matched peaks contribute to the similarity
  let sum = 0;
  for (const [i, j] of pairs) {
    const x = pa[i];
    const y = pb[j];
    sum += xlog2x(x + y) - xlog2x(x) - xlog2x(y);
  }
  return Math.max(0, Math.min(1, sum / 2));
}

const xlog2x = (v: number) => (v > 0 ? v * Math.log2(v) : 0);

function toProbability(y: Float64Array): Float64Array {
  let sum = 0;
  for (const v of y) sum += v;
  return y.map((v) => v / sum);
}
