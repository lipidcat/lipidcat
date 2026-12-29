import { lowerBound } from './library';
import type { AnchorPick, Db, Pol } from './types';

/**
 * Piecewise-linear RT map. Outside the points it follows the line through the outermost point and
 * the nearest one that is at least `span` min away: two standards that elute almost together
 * (LPC and LPE 18:1(d7), 0.09 min) say nothing about the slope.
 */
export function rtMap(from: number[], to: number[], span = 0): (rt: number) => number {
  const n = from.length;
  if (n < 2) throw new Error('At least 2 points are needed');
  const apart = (a: number, b: number) => Math.min(to[b] - to[a], from[b] - from[a]);
  let lo = 1;
  while (lo < n - 1 && apart(0, lo) < span) lo++;
  let hi = n - 2;
  while (hi > 0 && apart(hi, n - 1) < span) hi--;
  return (rt) => {
    const i = Math.min(Math.max(lowerBound(from, rt), 1), n - 1);
    const [a, b] = rt < from[0] ? [0, lo] : rt > from[n - 1] ? [n - 1, hi] : [i - 1, i];
    return to[a] + ((to[b] - to[a]) / (from[b] - from[a])) * (rt - from[a]);
  };
}

/** Shortest distance between two standards that define a slope, min */
const SPAN = 0.5;

/** Standards needed for a calibration typed in by hand, and for one found automatically. */
export const MIN_ANCHORS = 3;
export const MIN_AUTO = 5;

/** How far a standard may lie from a straight line, min. LC methods differ by more than a line, so keep it wide. */
const LINE_TOL = 1.5;

export type CalibrationIssue = 'too-few' | 'order' | null;

/** The first two standards in the wrong order: the RTs must rise like the reference RTs. */
export function swappedAnchors(db: Db, picks: AnchorPick[]): [number, number] | null {
  const sorted = [...picks].sort((a, b) => db.rtAnchors[a.anchor].rt - db.rtAnchors[b.anchor].rt);
  const i = sorted.findIndex((p, k) => k > 0 && !(p.rt > sorted[k - 1].rt));
  return i < 0 ? null : [sorted[i - 1].anchor, sorted[i].anchor];
}

export function checkAnchors(db: Db, picks: AnchorPick[]): CalibrationIssue {
  const ok = picks.filter((p) => Number.isFinite(p.rt) && p.rt > 0);
  if (ok.length < MIN_ANCHORS) return 'too-few';
  return swappedAnchors(db, ok) ? 'order' : null;
}

/** How far LC methods alone move a standard off the line between its neighbours: min, and min per min of distance to them */
const ODD = 0.5;
const ODD_PER_MIN = 0.35;

/** How badly the standards fit each other. Above 1: one RT is further off than LC methods explain. */
function misfit(db: Db, picks: AnchorPick[]): number {
  const sorted = [...picks].sort((a, b) => a.rt - b.rt);
  const ref = sorted.map((p) => db.rtAnchors[p.anchor].rt);
  return Math.max(
    ...sorted.map((p, i) => {
      const error = Math.abs(calibration(db, sorted.filter((q) => q !== p))(p.rt) - ref[i]);
      const before = i ? ref[i] - ref[i - 1] : Infinity;
      const after = i < ref.length - 1 ? ref[i + 1] - ref[i] : Infinity;
      return error / Math.max(ODD, ODD_PER_MIN / (1 / before + 1 / after));
    }),
  );
}

/** Standards one of which has a doubtful RT: those without which the others fit. Empty = all fit. */
export function oddAnchors(db: Db, picks: AnchorPick[]): number[] {
  if (picks.length < 4 || misfit(db, picks) <= 1) return [];
  const rest = picks.map((p) => misfit(db, picks.filter((q) => q !== p)));
  const best = Math.min(...rest);
  return picks.filter((_, i) => rest[i] <= 1 || rest[i] === best).map((p) => p.anchor);
}

/** User RT -> reference RT, from the picked internal standards. */
export function calibration(db: Db, picks: AnchorPick[]): (rt: number) => number {
  const sorted = [...picks].sort((a, b) => a.rt - b.rt);
  return rtMap(
    sorted.map((p) => p.rt),
    sorted.map((p) => db.rtAnchors[p.anchor].rt),
    SPAN,
  );
}

/**
 * Find the internal standards in a feature table. In positive mode only the nine that ionise well:
 * for the others a stray peak is more likely than the standard itself.
 * Every pair of candidate peaks defines a line (table RT vs reference RT). The line that
 * explains the most standards wins; each standard then takes the candidate next to it.
 */
export function findAnchors(db: Db, pol: Pol, mz: Float64Array, rt: Float64Array, ppm: number): AnchorPick[] {
  const order = Array.from(mz.keys())
    .filter((i) => mz[i] > 0 && rt[i] > 0)
    .sort((a, b) => mz[a] - mz[b]);
  const sortedMz = Float64Array.from(order, (i) => mz[i]);

  // up to 12 peaks per standard, closest m/z first
  const cands: { anchor: number; ref: number; rt: number }[] = [];
  db.rtAnchors.forEach((a, k) => {
    if (a.pol !== pol || (pol === 0 && !a.default)) return;
    const d = a.mz * ppm * 1e-6;
    const near: number[] = [];
    for (let i = lowerBound(sortedMz, a.mz - d); i < sortedMz.length && sortedMz[i] <= a.mz + d; i++) near.push(i);
    near.sort((x, y) => Math.abs(sortedMz[x] - a.mz) - Math.abs(sortedMz[y] - a.mz));
    for (const i of near.slice(0, 12)) cands.push({ anchor: k, ref: a.rt, rt: rt[order[i]] });
  });

  let best: { score: number; error: number; picks: AnchorPick[] } = { score: 0, error: Infinity, picks: [] };
  for (const p of cands) {
    for (const q of cands) {
      if (q.ref - p.ref < 3 || q.rt <= p.rt) continue;
      const slope = (q.rt - p.rt) / (q.ref - p.ref);
      if (slope < 0.3 || slope > 3) continue;
      // cands are grouped by anchor, so one pass finds the closest peak per standard
      const near: { anchor: number; ref: number; rt: number; d: number }[] = [];
      for (const c of cands) {
        const d = Math.abs(c.rt - (p.rt + slope * (c.ref - p.ref)));
        if (d > LINE_TOL) continue;
        const last = near[near.length - 1];
        if (last?.anchor === c.anchor) {
          if (d < last.d) near[near.length - 1] = { ...c, d };
        } else near.push({ ...c, d });
      }
      near.sort((x, y) => x.ref - y.ref);
      const kept: typeof near = [];
      for (const v of near) if (!kept.length || v.rt > kept[kept.length - 1].rt) kept.push(v);
      const error = kept.reduce((sum, v) => sum + v.d, 0);
      if (kept.length > best.score || (kept.length === best.score && error < best.error)) {
        best = { score: kept.length, error, picks: kept.map((v) => ({ anchor: v.anchor, rt: v.rt })) };
      }
    }
  }
  // three or four random peaks can line up by chance, so ask for more here
  return best.score >= MIN_AUTO ? best.picks : [];
}
