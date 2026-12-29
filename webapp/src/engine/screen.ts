import { lowerBound, type Library } from './library';
import { calibration } from './rt';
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
  dRt: number;
  rtOk: boolean;
  cos: number;
  evidence: number;
  distance: number;
  /** a lipid look-alike recorded for a container that the user did not choose */
  other: boolean;
  /** the row has MS/MS, but the entry has no spectrum to compare it with */
  blind: boolean;
}

/** Offsets used to measure how many matches arise by chance. */
const RT_SHIFTS = [-3.5, -2.5, -1.5, 1.5, 2.5, 3.5];
const MZ_SHIFTS = [-5, -4, -3, 3, 4, 5];
/** Reference RT range covered by the DB, min */
const RT_RANGE = [0.5, 28];

export interface Columns {
  mz: Float64Array;
  /** min */
  rt: Float64Array;
  /** min, on the reference scale */
  rtRef: Float64Array;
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
  o: Pick<ScreenOptions, 'columns' | 'rtUnit'>,
  extra?: Map<string, QuerySpectrum[]>,
): Omit<Columns, 'rtRef'> {
  const n = table.records.length;
  const c = o.columns;
  const mz = new Float64Array(n);
  const rt = new Float64Array(n);
  const label: string[] = new Array(n);
  const name: string[] = new Array(n);
  const ms2: Peaks[][] = new Array(n);
  const pol = new Int8Array(n);
  const div = o.rtUnit === 's' ? 60 : 1;
  for (let i = 0; i < n; i++) {
    const f = splitFields(table.records[i], table.delimiter);
    mz[i] = parseNumber(f[c.mz]);
    rt[i] = c.rt >= 0 ? parseNumber(f[c.rt]) / div : NaN;
    label[i] = (c.id >= 0 && f[c.id]) || String(i + 1);
    name[i] = c.name >= 0 ? (f[c.name] ?? '') : '';
    pol[i] = polarityOfAdduct(f[c.adduct]) ?? -1;
    const flat = c.ms2 >= 0 ? parseInlinePeaks(f[c.ms2]) : [];
    ms2[i] = flat.length
      ? [toPeaks(flat)]
      : (extra?.get(label[i]) ?? []).filter((s) => Math.abs(s.mz - mz[i]) <= LINK_TOL).map((s) => s.peaks);
  }
  return { mz, rt, label, name, ms2, pol };
}

export async function screen(
  lib: Library,
  cols: Omit<Columns, 'rtRef'>,
  o: ScreenOptions,
  /** called often; may wait (to keep the worker responsive) or throw (to cancel) */
  step?: (done: number, total: number) => void | Promise<void>,
): Promise<ScreenResult> {
  const t0 = performance.now();
  const n = cols.mz.length;
  const useRt = o.rtMode !== 'ignore';
  const toRef = o.rtMode === 'calibrate' ? calibration(lib.db, o.anchors) : (x: number) => x;
  const rtRef = cols.rt.map((x) => (useRt && Number.isFinite(x) ? toRef(x) : NaN));

  const r: ScreenResult = {
    rows: n,
    verdict: new Uint8Array(n),
    evidence: new Uint8Array(n),
    reason: new Uint8Array(n),
    feat: new Int32Array(n).fill(-1),
    mz: cols.mz,
    rt: cols.rt,
    rtRef,
    ppm: new Float32Array(n).fill(NaN),
    dRt: new Float32Array(n).fill(NaN),
    cosine: new Float32Array(n).fill(NaN),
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
    const all = candidates(lib, mz, rtRef[i], vecs, o);
    const cands = all.filter((c) => !c.other);
    r.candidates[i] = cands.length;
    if (!cands.length) continue;

    const best = cands[0];
    r.feat[i] = best.feat;
    r.evidence[i] = best.evidence;
    r.ppm[i] = best.ppm;
    r.dRt[i] = best.dRt;
    r.cosine[i] = best.cos;
    const named = isNamed(cols.name[i]);
    let [verdict, reason, pick] = decide(lib, cands, o, named);
    // a natural lipid stays one, whatever container was used
    if (verdict === REMOVE && all.length > cands.length) [verdict, reason, pick] = decide(lib, all, o, named);
    r.verdict[i] = verdict;
    r.reason[i] = reason;
    if (pick !== best) {
      r.feat[i] = pick.feat;
      r.evidence[i] = pick.evidence;
      r.ppm[i] = pick.ppm;
      r.dRt[i] = pick.dRt;
      r.cosine[i] = pick.cos;
    }
  }
  chanceRate(lib, r, o);
  r.ms = performance.now() - t0;
  return r;
}

/** DB features within the m/z window, best evidence first, then closest. `vecs`: the MS/MS of the row, the best one counts. */
function candidates(lib: Library, mz: number, rt: number, vecs: Vec[], o: ScreenOptions): Candidate[] {
  const { feat } = lib.db;
  const ix = lib.features[o.pol];
  const useRt = o.rtMode !== 'ignore' && Number.isFinite(rt);
  const d = mz * o.ppm * 1.01e-6;
  const out: Candidate[] = [];
  for (let k = lowerBound(ix.mz, mz - d); k < ix.mz.length && ix.mz[k] <= mz + d; k++) {
    const f = ix.feat[k];
    const other = o.containers !== 0 && !(feat.cont[f] & o.containers);
    if (other && feat.action[f] !== ACTION.lipid) continue;
    const ppm = ((mz - ix.mz[k]) / ix.mz[k]) * 1e6;
    if (Math.abs(ppm) > o.ppm) continue;
    const dRt = useRt ? rt - feat.rt[f] : NaN;
    const rtOk = useRt && Math.abs(dRt) <= o.rtTol;
    const spectra = vecs.length ? lib.spectraOf(f).filter((e) => lib.vector(e, 85)) : [];
    let cos = spectra.length ? 0 : NaN;
    for (const e of spectra) for (const v of vecs) cos = Math.max(cos, cosine(v, lib.vector(e, 85)).score);
    // outside the RT window only an MS/MS match is worth showing
    if (useRt && !rtOk && !(cos >= MATCH)) continue;
    const evidence = cos >= MATCH && (rtOk || !useRt) ? EVIDENCE.msms : rtOk ? EVIDENCE.mzRt : EVIDENCE.mz;
    out.push({
      feat: f, ppm, dRt, rtOk, cos, evidence, other,
      distance: Math.hypot(ppm / o.ppm, useRt ? dRt / o.rtTol : 0),
      blind: vecs.length > 0 && !spectra.length,
    });
  }
  return out.sort(
    (a, b) => b.evidence - a.evidence || (a.evidence === EVIDENCE.msms ? b.cos - a.cos : 0) || a.distance - b.distance,
  );
}

/**
 * Verdict rules, safest first:
 * 1. a lipid look-alike with m/z + RT or MS/MS support is never removed -> flag;
 *    MS/MS counts at any RT, because an unnamed entry can be an isomer or a fragment of the lipid
 * 2. m/z alone never removes a feature -> review
 * 3. MS/MS that disagrees, entries without usable MS/MS and features you already named -> review
 * 4. otherwise MS/MS, or m/z + RT -> remove
 */
function decide(lib: Library, cands: Candidate[], o: ScreenOptions, named: boolean): [number, number, Candidate] {
  const { action, grade } = lib.db.feat;
  const best = cands[0];
  const lipids = cands.filter((c) => action[c.feat] === ACTION.lipid);
  const lipid = lipids.find((c) => c.evidence >= Math.max(EVIDENCE.mzRt, best.evidence));
  if (lipid) return [FLAG, REASON.lipid, lipid];
  const twin = best.evidence > EVIDENCE.mz && lipids.find((c) => c.cos >= MATCH);
  if (twin) return [FLAG, REASON.lipid, { ...twin, evidence: EVIDENCE.msms }];
  if (best.evidence === EVIDENCE.mz) {
    return [REVIEW, best.cos >= MATCH ? REASON.rtDiffers : REASON.mzOnly, best];
  }
  if (named) return [REVIEW, REASON.named, best];
  if (best.evidence === EVIDENCE.msms) return [REMOVE, REASON.msms, best];
  if (grade[best.feat] === GRADE_D) {
    // prefer an entry with MS/MS if one fits as well
    const primary = cands.find((c) => c.evidence === EVIDENCE.mzRt && grade[c.feat] !== GRADE_D);
    if (!primary) return [REVIEW, REASON.noEntryMsms, best];
    return mzRtVerdict(primary, o);
  }
  return mzRtVerdict(best, o);
}

function mzRtVerdict(c: Candidate, o: ScreenOptions): [number, number, Candidate] {
  if (c.blind) return [REVIEW, REASON.noEntryMsms, c];
  if (c.cos < WEAK) return [REVIEW, REASON.msmsDisagrees, c];
  if (o.strict) return [REVIEW, REASON.strict, c];
  return [REMOVE, REASON.mzRt, c];
}

/**
 * Expected number of chance matches among the rows without MS/MS proof. The rows without a match are looked
 * up again with the RT (or, without RT, the m/z) shifted out of its window. A row that is hit with the
 * probability p stands for p / (1 - p) rows that did match by chance.
 */
function chanceRate(lib: Library, r: ScreenResult, o: ScreenOptions): void {
  const { feat } = lib.db;
  const ix = lib.features[o.pol];
  const useRt = o.rtMode !== 'ignore';
  const hit = (mz: number, rt: number) => {
    const d = mz * o.ppm * 1e-6;
    for (let k = lowerBound(ix.mz, mz - d); k < ix.mz.length && ix.mz[k] <= mz + d; k++) {
      const f = ix.feat[k];
      if (o.containers && !(feat.cont[f] & o.containers)) continue;
      if (!useRt || Math.abs(rt - feat.rt[f]) <= o.rtTol) return true;
    }
    return false;
  };
  const rows: number[] = [];
  for (let i = 0; i < r.rows; i++) {
    if (r.evidence[i] === EVIDENCE.msms || r.reason[i] === REASON.noMz || r.reason[i] === REASON.otherPol) continue;
    if (useRt && !Number.isFinite(r.rtRef[i])) continue;
    if (r.evidence[i] === (useRt ? EVIDENCE.mzRt : EVIDENCE.mz)) r.unproven++;
    else rows.push(i);
  }
  let sum = 0;
  for (const i of rows) {
    let tried = 0;
    let hits = 0;
    for (const s of useRt ? RT_SHIFTS : MZ_SHIFTS) {
      // a wide window is shifted further, so that it never overlaps the original one
      const rt = r.rtRef[i] + s + Math.sign(s) * 2 * Math.max(0, o.rtTol - 0.5);
      if (useRt && (rt < RT_RANGE[0] || rt > RT_RANGE[1])) continue;
      tried++;
      if (useRt ? hit(r.mz[i], rt) : hit(r.mz[i] * (1 + s * o.ppm * 1e-6), 0)) hits++;
    }
    if (tried) sum += Math.min(1, hits / (tried - hits));
  }
  r.chance = Math.min(r.unproven, sum);
}

/* ---------------------------------------------------------------- export */

/** With another RT the match counts as m/z only, but its MS/MS is the reason to list it. */
export const evidenceText = (r: ScreenResult, i: number) =>
  r.reason[i] === REASON.rtDiffers ? 'm/z + MS/MS' : ['', 'm/z', 'm/z + RT', 'MS/MS'][r.evidence[i]];

const REASON_CODE = [
  '', 'msms_match', 'mz_rt_match', 'lipid_look_alike', 'mz_only', 'entry_without_msms', 'already_named',
  'msms_disagrees', 'rt_differs', 'strict_mode', 'no_mz', 'other_polarity',
];

const COLUMNS = [
  'verdict', 'evidence', 'reason', 'feature_id', 'name', 'formula', 'category', 'db_action', 'annotation_level',
  'grade', 'containers', 'ppm', 'dRT_min', 'cosine', 'db_version',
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
        num(r.dRt[i], 3),
        num(r.cosine[i], 3),
        version,
      );
    } else cells.push(...new Array(11).fill(''), version);
    out.push(pad(t.records[i], widths[i]) + cells.map(q).join(t.delimiter));
  }
  return out.join('\r\n') + '\r\n';
}

export const counts = (r: ScreenResult) => {
  const c = [0, 0, 0, 0];
  for (const v of r.verdict) c[v]++;
  return { keep: c[KEEP], review: c[REVIEW], flag: c[FLAG], remove: c[REMOVE] };
};
