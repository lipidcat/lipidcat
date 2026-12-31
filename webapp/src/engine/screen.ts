import { lowerBound, type Library } from './library';
import { MATCH, WEAK } from './search';
import { cosine, prepare, type Vec } from './similarity';
import { toPeaks } from './spectra-io';
import { isNamed, parseInlinePeaks, parseNumber, polarityOfAdduct, quoteField, splitFields, type ParsedTable } from './table';
import {
  ACTION,
  EVIDENCE,
  GRADE_D,
  REASON,
  VERDICTS,
  type Peaks,
  type QuerySpectrum,
  type ScreenOptions,
  type ScreenResult,
} from './types';

const KEEP = VERDICTS.indexOf('keep');
const REVIEW = VERDICTS.indexOf('review');
const FLAG = VERDICTS.indexOf('flag');
const REMOVE = VERDICTS.indexOf('remove');

interface Candidate {
  feat: number;
  ppm: number;
  cos: number;
  matched: number;
  evidence: number;
  /** a lipid look-alike recorded for a container that the user did not choose */
  other: boolean;
  /** the row has MS/MS, but the entry has no spectrum to compare it with */
  blind: boolean;
}

/** Offsets (in multiples of ppm tolerance) used to measure how many m/z-only matches arise by chance. */
const MZ_SHIFTS = [-5, -4, -3, 3, 4, 5];

export interface Columns {
  mz: Float64Array;
  label: string[];
  name: string[];
  /** MS/MS spectra of each row */
  ms2: Peaks[][];
  /** polarity that the row states, -1 = none */
  pol: Int8Array;
}

/** Largest m/z difference between a row and a spectrum with its ID, Da. IDs such as 1, 2, 3 fit any file. */
const LINK_TOL = 0.05;

/** MS/MS spectra by the row they belong to (FEATURE_ID or SCANS). */
export function spectraByRow(spectra: QuerySpectrum[]): Map<string, QuerySpectrum[]> {
  const out = new Map<string, QuerySpectrum[]>();
  for (const s of spectra) {
    if (!s.key) continue;
    const old = out.get(s.key);
    if (old) old.push(s);
    else out.set(s.key, [s]);
  }
  return out;
}

/** Read the needed columns of a parsed table. `extra` holds MS/MS spectra by row ID. */
export function readColumns(
  table: ParsedTable,
  o: Pick<ScreenOptions, 'columns'>,
  extra?: Map<string, QuerySpectrum[]>,
): Columns {
  const n = table.records.length;
  const c = o.columns;
  const mz = new Float64Array(n);
  const label: string[] = new Array(n);
  const name: string[] = new Array(n);
  const ms2: Peaks[][] = new Array(n);
  const pol = new Int8Array(n);
  for (let i = 0; i < n; i++) {
    const f = splitFields(table.records[i], table.delimiter);
    mz[i] = parseNumber(f[c.mz]);
    label[i] = (c.id >= 0 && f[c.id]) || String(i + 1);
    name[i] = c.name >= 0 ? (f[c.name] ?? '') : '';
    pol[i] = polarityOfAdduct(f[c.adduct]) ?? -1;
    const flat = c.ms2 >= 0 ? parseInlinePeaks(f[c.ms2]) : [];
    ms2[i] = flat.length
      ? [toPeaks(flat)]
      : (extra?.get(label[i]) ?? []).filter((s) => Math.abs(s.mz - mz[i]) <= LINK_TOL).map((s) => s.peaks);
  }
  return { mz, label, name, ms2, pol };
}

export async function screen(
  lib: Library,
  cols: Columns,
  o: ScreenOptions,
  /** called often; may wait (to keep the worker responsive) or throw (to cancel) */
  step?: (done: number, total: number) => void | Promise<void>,
): Promise<ScreenResult> {
  const t0 = performance.now();
  const n = cols.mz.length;

  const r: ScreenResult = {
    rows: n,
    verdict: new Uint8Array(n),
    evidence: new Uint8Array(n),
    reason: new Uint8Array(n),
    feat: new Int32Array(n).fill(-1),
    mz: cols.mz,
    ppm: new Float32Array(n).fill(NaN),
    cosine: new Float32Array(n).fill(NaN),
    matched: new Uint16Array(n),
    candidates: new Uint16Array(n),
    label: cols.label,
    name: cols.name,
    withMs2: 0,
    otherPol: 0,
    unproven: 0,
    chance: 0,
    ms: 0,
  };

  // A table with ions of both polarities: those of the other one have no entries to be compared with.
  const mixed = cols.pol.includes(0) && cols.pol.includes(1);

  for (let i = 0; i < n; i++) {
    if (step && i % 100 === 0) await step(i, n);
    const mz = cols.mz[i];
    if (!(mz > 0)) {
      r.reason[i] = REASON.noMz;
      continue;
    }
    if (mixed && cols.pol[i] === 1 - o.pol) {
      r.reason[i] = REASON.otherPol;
      r.otherPol++;
      continue;
    }
    const vecs = cols.ms2[i].map((p) => prepare(p, mz, 85)).filter((v) => v !== null);
    if (vecs.length) r.withMs2++;
    const all = candidates(lib, mz, vecs, o);
    const cands = all.filter((c) => !c.other);
    r.candidates[i] = cands.length;
    if (!cands.length) continue;

    const best = cands[0];
    r.feat[i] = best.feat;
    r.evidence[i] = best.evidence;
    r.ppm[i] = best.ppm;
    r.cosine[i] = best.cos;
    r.matched[i] = best.matched;
    const named = isNamed(cols.name[i]);
    let [verdict, reason, pick] = decide(lib, cands, named);
    // a natural lipid stays one, whatever container was used
    if (verdict === REMOVE && all.length > cands.length) [verdict, reason, pick] = decide(lib, all, named);
    r.verdict[i] = verdict;
    r.reason[i] = reason;
    if (pick !== best) {
      r.feat[i] = pick.feat;
      r.evidence[i] = pick.evidence;
      r.ppm[i] = pick.ppm;
      r.cosine[i] = pick.cos;
      r.matched[i] = pick.matched;
    }
  }
  chanceRate(lib, r, o);
  r.ms = performance.now() - t0;
  return r;
}

/** DB features within the m/z window, best evidence first, then highest cosine, then closest m/z. */
function candidates(lib: Library, mz: number, vecs: Vec[], o: ScreenOptions): Candidate[] {
  const { feat } = lib.db;
  const ix = lib.features[o.pol];
  const d = mz * o.ppm * 1.01e-6;
  const out: Candidate[] = [];
  for (let k = lowerBound(ix.mz, mz - d); k < ix.mz.length && ix.mz[k] <= mz + d; k++) {
    const f = ix.feat[k];
    const other = o.containers !== 0 && !(feat.cont[f] & o.containers);
    if (other && feat.action[f] !== ACTION.lipid) continue;
    const ppm = ((mz - ix.mz[k]) / ix.mz[k]) * 1e6;
    if (Math.abs(ppm) > o.ppm) continue;
    const spectra = vecs.length ? lib.spectraOf(f).filter((e) => lib.vector(e, 85)) : [];
    let cos = spectra.length ? 0 : NaN;
    let matched = 0;
    for (const e of spectra) {
      const ref = lib.vector(e, 85);
      for (const v of vecs) {
        const res = cosine(v, ref);
        const nMatched = res.pairs.length;
        if (res.score > cos || (res.score === cos && nMatched > matched)) {
          cos = res.score;
          matched = nMatched;
        }
      }
    }
    const evidence = cos >= MATCH ? EVIDENCE.msms : EVIDENCE.mz;
    out.push({
      feat: f,
      ppm,
      cos,
      matched,
      evidence,
      other,
      blind: vecs.length > 0 && !spectra.length,
    });
  }
  const cosRank = (c: Candidate) => (c.cos >= WEAK ? c.cos : -1);
  return out.sort(
    (a, b) => b.evidence - a.evidence || cosRank(b) - cosRank(a) || Math.abs(a.ppm) - Math.abs(b.ppm),
  );
}

/**
 * Strictly RT-free verdict rules, safest first:
 * 1. a lipid look-alike with MS/MS match (cosine >= MATCH) is never removed -> flag
 * 2. MS1-only (m/z without MS/MS), Grade D without MS/MS, weak/disagreeing MS/MS, or already-named -> review
 * 3. otherwise confirmed MS/MS match (cosine >= MATCH) -> remove
 */
function decide(lib: Library, cands: Candidate[], named: boolean): [number, number, Candidate] {
  const { action, grade } = lib.db.feat;
  const best = cands[0];
  if (best.evidence === EVIDENCE.msms) {
    const lipid = cands.find((c) => action[c.feat] === ACTION.lipid && c.evidence === EVIDENCE.msms);
    if (lipid) return [FLAG, REASON.lipid, lipid];
    if (named) return [REVIEW, REASON.named, best];
    return [REMOVE, REASON.msms, best];
  }
  // Without an MS/MS match (>= MATCH), NEVER remove automatically.
  if (best.cos >= WEAK) return [REVIEW, REASON.weakMsms, best];
  if (best.blind) return [REVIEW, REASON.noEntryMsms, best];
  if (best.cos < WEAK) return [REVIEW, REASON.msmsDisagrees, best];
  if (grade[best.feat] === GRADE_D) {
    const primary = cands.find((c) => grade[c.feat] !== GRADE_D);
    if (!primary) return [REVIEW, REASON.noEntryMsms, best];
    return [REVIEW, REASON.mzOnly, primary];
  }
  return [REVIEW, REASON.mzOnly, best];
}

/**
 * Expected number of chance matches among the rows without MS/MS proof. The rows without a match are looked
 * up again with the m/z shifted out of its window. A row that is hit with the probability p stands for
 * p / (1 - p) rows that did match by chance.
 */
function chanceRate(lib: Library, r: ScreenResult, o: ScreenOptions): void {
  const { feat } = lib.db;
  const ix = lib.features[o.pol];
  const hit = (mz: number) => {
    const d = mz * o.ppm * 1.01e-6;
    for (let k = lowerBound(ix.mz, mz - d); k < ix.mz.length && ix.mz[k] <= mz + d; k++) {
      const f = ix.feat[k];
      if (o.containers && !(feat.cont[f] & o.containers)) continue;
      if (Math.abs(((mz - ix.mz[k]) / ix.mz[k]) * 1e6) <= o.ppm) return true;
    }
    return false;
  };
  const rows: number[] = [];
  for (let i = 0; i < r.rows; i++) {
    if (r.evidence[i] === EVIDENCE.msms || r.reason[i] === REASON.noMz || r.reason[i] === REASON.otherPol) continue;
    if (r.evidence[i] === EVIDENCE.mz) r.unproven++;
    else rows.push(i);
  }
  let sum = 0;
  for (const i of rows) {
    let hits = 0;
    for (const s of MZ_SHIFTS) {
      if (hit(r.mz[i] * (1 + s * o.ppm * 1e-6))) hits++;
    }
    sum += Math.min(1, hits / (MZ_SHIFTS.length - hits));
  }
  r.chance = Math.min(r.unproven, sum);
}

/* ---------------------------------------------------------------- export */

export const evidenceText = (r: ScreenResult, i: number) => ['', 'm/z', 'MS/MS'][r.evidence[i]];

const REASON_CODE = [
  '', 'msms_match', 'lipid_look_alike', 'mz_only', 'entry_without_msms', 'already_named',
  'msms_disagrees', 'weak_msms', 'no_mz', 'other_polarity',
];

const COLUMNS = [
  'verdict', 'evidence', 'reason', 'feature_id', 'name', 'formula', 'category', 'db_action', 'annotation_level',
  'grade', 'containers', 'ppm', 'cosine', 'db_version',
].map((c) => `LipidCAT_${c}`);

/** The user's table plus LipidCAT columns. `keepOnly` drops the rows marked for removal. */
export function exportTable(lib: Library, t: ParsedTable, r: ScreenResult, keepOnly: boolean): string {
  const { feat, comp, vocab, strings, version } = lib.db;
  const q = (v: string | number) => quoteField(v, t.delimiter);
  const num = (v: number, d: number) => (Number.isFinite(v) ? v.toFixed(d).replace('.', t.decimal) : '');
  const width = (rec: string) => splitFields(rec, t.delimiter).length;
  const head = t.header || t.columns.map(q).join(t.delimiter);
  // rows can be ragged: pad every line to the widest one, so new columns stay aligned
  let widest = width(head);
  const widths = t.records.map((rec) => {
    const w = width(rec);
    if (w > widest) widest = w;
    return w;
  });
  const pad = (rec: string, w: number) => rec + t.delimiter.repeat(widest - w + 1);
  const out = [...t.preamble, pad(head, width(head)) + COLUMNS.join(t.delimiter)];
  for (let i = 0; i < r.rows; i++) {
    if (keepOnly && r.verdict[i] === REMOVE) continue;
    const f = r.feat[i];
    const cells: (string | number)[] = [VERDICTS[r.verdict[i]], evidenceText(r, i), REASON_CODE[r.reason[i]]];
    if (f >= 0) {
      const c = feat.comp[f];
      cells.push(
        feat.id[f],
        strings[comp.name[c]] || 'Unknown',
        strings[comp.formula[c]],
        vocab.categories[comp.cat[c]].label,
        vocab.actions[feat.action[f]],
        vocab.levels[feat.level[f]],
        vocab.grades[feat.grade[f]],
        vocab.containers.filter((_, k) => feat.cont[f] & (1 << k)).join('+'),
        num(r.ppm[i], 2),
        num(r.cosine[i], 3),
        version,
      );
    } else cells.push(...new Array(10).fill(''), version);
    out.push(pad(t.records[i], widths[i]) + cells.map(q).join(t.delimiter));
  }
  return out.join('\r\n') + '\r\n';
}

export const counts = (r: ScreenResult) => {
  const c = [0, 0, 0, 0];
  for (const v of r.verdict) c[v]++;
  return { keep: c[KEEP], review: c[REVIEW], flag: c[FLAG], remove: c[REMOVE] };
};
