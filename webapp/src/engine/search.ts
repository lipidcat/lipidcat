import type { Library } from './library';
import { cosine, entropySimilarity, prepare } from './similarity';
import { ACTION, type QueryResult, type QuerySpectrum, type SearchOptions, type SpectrumHit } from './types';

/** Benchmarked score limits (ref_db/audit/v0_3_1_audit_report.md). */
export const MATCH = 0.7;
export const WEAK = 0.5;

/** Search one spectrum. Keeps the best spectrum per entry, best score first. */
export function searchOne(lib: Library, q: QuerySpectrum, o: SearchOptions): QueryResult {
  const { db } = lib;
  const pol = q.pol ?? o.pol;
  const vq = prepare(q.peaks, q.mz, o.minMz);
  const best = new Map<string, SpectrumHit>();

  for (const e of lib.near(pol, q.mz, o.ppm)) {
    if (o.scope === 'core' && !e.core) continue;
    const dRt = q.rt === null ? null : q.rt - e.rt;
    if (o.rtTol !== null && dRt !== null && !(Math.abs(dRt) <= o.rtTol)) continue;
    const vr = lib.vector(e, o.minMz);
    const m = cosine(vq, vr, o.tol);
    const hit: SpectrumHit = {
      kind: e.kind,
      index: e.index,
      feat: e.feat,
      ppm: ((q.mz - e.mz) / e.mz) * 1e6,
      dRt,
      cosine: m.score,
      entropy: entropySimilarity(vq, vr, m.pairs),
      matched: m.pairs.length,
    };
    // standards: one entry per analyte ion
    const key = e.kind === 'db' ? `f${e.feat}` : `s${db.std.name[e.index]}|${db.std.adduct[e.index]}|${db.std.iso[e.index]}`;
    const old = best.get(key);
    if (!old || hit.cosine > old.cosine) best.set(key, hit);
  }

  const hits = [...best.values()].sort(
    (a, b) => b.cosine - a.cosine || b.entropy - a.entropy || Math.abs(a.ppm) - Math.abs(b.ppm),
  );
  return { ...judge(lib, hits), hits: hits.slice(0, 50), candidates: hits.length, usable: vq ? vq.mz.length : 0 };
}

/** A lipid look-alike among the good matches always wins: such a peak must not be deleted. */
function judge(lib: Library, hits: SpectrumHit[]): Pick<QueryResult, 'verdict' | 'decisive'> {
  const { action } = lib.db.feat;
  const good = hits.filter((h) => h.cosine >= MATCH);
  if (good.length) {
    const lipid = good.findIndex((h) => h.kind === 'db' && action[h.feat] === ACTION.lipid);
    return lipid >= 0 ? { verdict: 'flag', decisive: lipid } : { verdict: 'remove', decisive: 0 };
  }
  if (hits.length && hits[0].cosine >= WEAK) return { verdict: 'review', decisive: 0 };
  return { verdict: 'keep', decisive: -1 };
}
