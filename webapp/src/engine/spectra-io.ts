import { peaksOf } from './bundle';
import { joinThousands, lastHasNoName, parseInlinePeaks, parseNumber, splitFields } from './table';
import type { Db, Peaks, Pol, QuerySpectrum } from './types';

/* ------------------------------------------------------------------ read */

export type SpectrumFormat = 'mgf' | 'msp' | 'peaks';

/** `[^\S\r\n]` = a space on the same line. `\s` would run through thousands of empty lines again and again. */
export function detectSpectrumFormat(text: string): SpectrumFormat {
  if (/^[^\S\r\n]*BEGIN IONS/im.test(text)) return 'mgf';
  if (/^[^\S\r\n]*(num ?peaks|precursor_?m\/?z|name)[^\S\r\n]*:/im.test(text)) return 'msp';
  return 'peaks';
}

/** Build sorted peaks from a flat [mz, int, ...] list. */
export function toPeaks(flat: number[]): Peaks {
  const n = flat.length / 2;
  const order = Array.from({ length: n }, (_, i) => i).sort((a, b) => flat[2 * a] - flat[2 * b]);
  return {
    mz: Float64Array.from(order, (i) => flat[2 * i]),
    int: Float64Array.from(order, (i) => flat[2 * i + 1]),
  };
}

type Peak = [mz: number, intensity: number];

const add = (p: Peak | null, out: number[]) => {
  if (p && p[0] > 0 && p[1] > 0) out.push(...p);
};

/** The m/z shows the decimal sign. The other sign separates thousands: "57.0702 12,345", "57,0702 12.345". */
const plainNumber = (mz: string, value: string) =>
  (/\.\d+$/.test(mz) && /^\d{1,3}(,\d{3})+$/.test(value)) || (/,\d+$/.test(mz) && /^\d{1,3}(\.\d{3})+$/.test(value))
    ? value.replace(/[.,]/g, '')
    : value;

/** The first two cells, or null if they do not hold an m/z and an intensity. "57.070,100" is not an m/z of 57070.1 */
function pair([mz = '', value = '']: string[]): Peak | null {
  const m = parseNumber(mz);
  const v = parseNumber(plainNumber(mz, value));
  return m < 10_000 && v >= 0 && !/^0\d/.test(value) ? [m, v] : null;
}

/** "57.0702 100": nearly all lines look like this, and a file can hold millions of them. */
const USUAL = /^\s*(\d+(?:\.\d+)?)[ \t]+(\d+(?:\.\d+)?(?:e[+-]?\d+)?)\s*$/i;

/** Several peaks on one line, separated by semicolons: "mz int; mz int", "mz,int;mz,int" and "57,07 12; 97,1 80" */
const PAIRS = [/^\s*\d[\d.]*\s+\d/, /^\s*\d+\.\d+,\s*\d/, /^\s*\d+,\d+\s+\d/];

/** One line of a peak list: "mz int", "mz,int", "mz;int", "mz:int mz:int", "mz int; mz int", "mz,int;mz,int", "mz int, mz int". */
export function parsePeakLine(line: string, out: number[]): void {
  const usual = USUAL.exec(line);
  if (usual) {
    add([Number(usual[1]), Number(usual[2])], out);
    return;
  }
  if (/^\s*(?:\d[\d.]*|\d+,\d+):\d/.test(line)) {
    for (const x of parseInlinePeaks(line)) out.push(x);
    return;
  }
  // Excel puts quotes around "1,234" in a CSV file
  if (/(^|[,;\t]) *"\d[\d.,]*"/.test(line)) {
    const peak = pair(splitFields(line, ['\t', ';', ','].find((d) => line.includes(d)) ?? ','));
    if (peak) return add(peak, out);
  }
  const text = line
    .replace(/"[^"]*"/g, ' ') // annotations
    .replace(/(\d\s+[\d.]+(?:e[+-]?\d+)?),\s+(?=\d[\d.]*\s+\d)/gi, '$1; '); // "mz int, mz int"
  const parts = text.split(/[;|]/);
  // if not every part is a pair, the semicolon separates the columns
  const several = PAIRS.some((p) => parts.every((x) => p.test(x) || !/^\s*\d/.test(x)));
  for (const part of several ? parts : [text]) {
    const clean = part.trim();
    if (!/^\d/.test(clean)) continue;
    // beside a space, tab or semicolon the comma belongs to the number: "57,0705 49,15", "147.1170 12,345"
    let peak = pair(clean.split(/(?:,?[\s;|])+/));
    // "57.07,12", also with a note behind it
    if (!peak && !/^\d+,\d+\s*[\t;|]/.test(clean)) peak = pair(clean.split(/[\s,;|]+/));
    add(peak, out);
  }
}

/** "Positive", "1+", "+1", "[M+H]+". A charge without a sign, or 0, states no polarity. */
function polarityOf(text: string | undefined): Pol | null {
  const t = (text ?? '').trim().toLowerCase();
  if (/^(p|pos|positive|\+|\+?[1-9]\d*\+?)$/.test(t) && !/^\d+$/.test(t)) return 0;
  if (/^(n|neg|negative|-|-?[1-9]\d*-?)$/.test(t) && !/^\d+$/.test(t)) return 1;
  const ion = /\]\d*([+-])\d*$/.exec(t);
  return ion ? (ion[1] === '+' ? 0 : 1) : null;
}

/** "PRECURSOR_MZ", "Precursor m/z" and "PrecursorMZ" are the same field. */
const fieldOf = (name: string) => name.toUpperCase().replace(/[^A-Z0-9]/g, '');
/** The number at the start of a field: "283.2654 1000", "4.25 min" */
const numberOf = (text: string | undefined) => parseNumber(/^-?[\d.,]+(e[+-]?\d+)?/i.exec(text?.trim() ?? '')?.[0]);
/** RT in minutes, or null */
const minutes = (rt: number) => (rt > 0 ? rt : null);
const isMs1 = (level: string | undefined) => /^(ms)?1(\.0+)?$/i.test(level?.trim() ?? '');

export interface ReadResult {
  spectra: QuerySpectrum[];
  /** records without precursor or peaks, or MS1 scans */
  skipped: number;
}

export function readMgf(text: string): ReadResult {
  const spectra: QuerySpectrum[] = [];
  let skipped = 0;
  let meta: Record<string, string> | null = null;
  let flat: number[] = [];
  for (const raw of text.split(/\r\n|\n|\r/)) {
    const line = raw.trim();
    if (/^BEGIN IONS$/i.test(line)) {
      meta = {};
      flat = [];
    } else if (/^END IONS$/i.test(line)) {
      const m = meta ?? {};
      const mz = numberOf(m.PEPMASS ?? m.PRECURSORMZ);
      if (mz > 0 && flat.length && !isMs1(m.MSLEVEL)) {
        spectra.push({
          title:
            m.TITLE || m.NAME || m.COMPOUNDNAME ||
            (m.FEATUREID ? `Feature ${m.FEATUREID}` : m.SCANS ? `Scan ${m.SCANS}` : `Spectrum ${spectra.length + 1}`),
          mz,
          pol: polarityOf(m.IONMODE) ?? polarityOf(m.ADDUCT ?? m.ION) ?? polarityOf(m.CHARGE),
          rt: minutes(numberOf(m.RTINSECONDS) / 60) ?? minutes(numberOf(m.RTINMINUTES)),
          peaks: toPeaks(flat),
          key: m.FEATUREID ?? m.SCANS,
        });
      } else skipped++;
      meta = null;
    } else if (meta && line) {
      const eq = line.indexOf('=');
      if (eq > 0 && !/^\d/.test(line)) meta[fieldOf(line.slice(0, eq))] = line.slice(eq + 1).trim();
      else parsePeakLine(line, flat);
    }
  }
  return { spectra, skipped };
}

export function readMsp(text: string): ReadResult {
  const spectra: QuerySpectrum[] = [];
  let skipped = 0;
  let meta: Record<string, string> = {};
  let flat: number[] = [];
  let inPeaks = false;

  const flush = () => {
    if (!Object.keys(meta).length && !flat.length) return;
    const mz = numberOf(meta.PRECURSORMZ ?? meta.PEPMASS);
    if (mz > 0 && flat.length && !isMs1(meta.MSLEVEL ?? meta.SPECTRUMTYPE)) {
      const rt = meta.RETENTIONTIME ?? meta.RT;
      spectra.push({
        title: meta.NAME || `Spectrum ${spectra.length + 1}`,
        mz,
        pol: polarityOf(meta.IONMODE) ?? polarityOf(meta.PRECURSORTYPE) ?? polarityOf(meta.ADDUCT),
        rt: minutes(/\d\s*s(ec|econds?)?$/i.test(rt?.trim() ?? '') ? numberOf(rt) / 60 : numberOf(rt)),
        peaks: toPeaks(flat),
      });
    } else skipped++;
    meta = {};
    flat = [];
    inPeaks = false;
  };

  for (const raw of text.split(/\r\n|\n|\r/)) {
    const line = raw.trim();
    if (!line) {
      if (inPeaks) flush();
      continue;
    }
    const kv = /^([A-Za-z][\w /$#-]*?)\s*:\s*(.*)$/.exec(line);
    if (kv && !/^\d/.test(line)) {
      const key = fieldOf(kv[1]);
      if (key === 'NAME' && inPeaks) flush();
      if (key === 'NUMPEAKS') inPeaks = true;
      else meta[key] = kv[2].trim();
    } else if (inPeaks) parsePeakLine(line, flat);
  }
  flush();
  return { spectra, skipped };
}

/** Free peak list: pairs, or a table copied from another program. */
export function readPeakList(text: string): Peaks {
  // behind a tab, a space inside a number separates thousands: "57.0702<tab>12 345"
  const joined = joinThousands(text).replace(/\t\d{1,3}(?: \d{3})+(?=[.,]\d+[\t\r\n]|[\t\r\n]|$)/g, (n) => n.replace(/ /g, ''));
  const lines = joined.split(/\r\n|\n|\r/).filter((l) => /[^\s=_-]/.test(l)); // no empty lines, no lines of dashes
  const flat = readPeakTable(lines);
  if (flat?.length === 0 && !isNumbered(lines)) for (const line of lines) parsePeakLine(line, flat);
  return toPeaks(flat ?? []);
}

const MZ_NAME = /^[#%]? ?((ms2|ion|fragment|product|peak|centroid|average|accurate|exact|found|obs(erved)?|exp(erimental)?|meas(ured)?)[ ._-]*(ion[ _-]*)?)?(m[/._]?z|mass(e|es)?([ /_-]*(to[ _-]*)?charge)?)([ ._-]*(obs|exp|meas|found|value|ratio)[a-z]*\.?)?(, ?(da|th|u))?\s*([([].*[)\]])?$|^x ?\(thomp?sons?\)$/i;
const INTENSITY_NAME = /^((rel|abs|norm)[a-z]*[ ._-]*)?(i|int\.?|intens\.?|intensity|abund\.?|abundance|height|counts?)\s*(%|, ?(%|cps|counts?)|[([](%|cps|counts?|a\.? ?u\.?|(rel|abs|arb)[^)\]]*)[)\]])?$/i;

const isMz = (name: string) => MZ_NAME.test(name);

/** Column with the peak intensities. -1: none, or several could be it ("Area S1", "Area S2"). */
export function intensityColumn(columns: string[]): number {
  const known = columns.findIndex((c) => INTENSITY_NAME.test(c.trim()));
  if (known >= 0) return known;
  const similar = columns.map((c, i) => (/inten|abund|height|area|signal|response|counts|relative/i.test(c) ? i : -1)).filter((i) => i >= 0);
  return similar.length === 1 ? similar[0] : -1;
}

/** Column names separated by spaces only: "m/z  Rel. Int. (%)" are two. MassBank writes "PK$PEAK:" in front. */
const headerWords = (l: string) =>
  l.replace(/^\s*PK\$PEAK:/i, '').replace(/\s+(?=[([])/g, '').replace(/\b((?:rel|abs|norm)[a-z]*\.?)\s+(?=int|abund)/gi, '$1').trim().split(/\s+/);

/**
 * A table with a header, e.g. "# | m/z | Res. | S/N | I" (Bruker), "m/z | z | Abund" (Agilent) or
 * "Intensity, m/z". The header tells which columns to read. null: it does not say where the intensities are.
 */
function readPeakTable(lines: string[]): number[] | null {
  let unclear = false;
  for (let h = 0; h < Math.min(10, lines.length - 1); h++) {
    if (/^\s*\d/.test(lines[h])) continue;
    const delimiter = ['\t', '|', ';', ','].find((d) => lines[h].includes(d));
    const cells = (l: string) => (delimiter ? splitFields(l, delimiter) : l.trim().split(/\s+/));
    const head = delimiter ? cells(lines[h]) : headerWords(lines[h]);
    const first = cells(lines[h + 1]);
    if (head[0] === '#' && head.length === first.length + 1 && !/^[01]$/.test(first[0])) head.shift();
    // R writes no header for the row names
    else if (head.length === first.length - 1 && first[first.length - 1] && !lastHasNoName(head, first, head.findIndex(isMz))) head.unshift('');
    const mz = head.findIndex(isMz);
    // with a number it is a title: "MS/MS of m/z 647.4590"
    if (head.some((c) => /^\d/.test(c))) continue;
    if (mz < 0) {
      // "Ion | z | Intensity": the second column is not the intensity
      unclear ||= !!delimiter && head.length === first.length && intensityColumn(head) > 1;
      continue;
    }
    // two words without a delimiter can also be a title: "Mass list", "Fragment m/z"
    const named = intensityColumn(head);
    const int = head.length === 2 && (delimiter || named >= 0 || /^\d+[.,]\d/.test(first[mz])) ? 1 - mz : named;
    // without a delimiter, a name of several words moves the columns behind it
    const moved = !delimiter && head.length !== first.length && !(mz === 0 && int === 1);
    if (int < 0 || moved) {
      unclear ||= first.length > 2 && (!!delimiter || head.length > 2);
      // "m/z z Abund": the first row can be one without z
      unclear ||= moved && int > mz + 1 && lines.slice(h + 1).some((l) => /^\s*\d+[.,]\d/.test(l) && cells(l).length > 2);
      continue;
    }
    const flat: number[] = [];
    let lost = false;
    for (const line of lines.slice(h + 1)) {
      const row = cells(line);
      const peak = pair([row[mz], row[int]]);
      // without a delimiter, an empty cell moves the cells behind it
      lost ||= !delimiter && !peak && row.length > 1 && /^\d+[.,]\d+$/.test(row[mz]);
      add(peak, flat);
    }
    if (flat.length) return lost ? null : flat;
  }
  return unclear ? null : [];
}

/** Lines that start with 1, 2, 3 ... belong to a table without its header. The columns are not guessed. */
function isNumbered(lines: string[]): boolean {
  const first = lines.filter((l) => /^\s*\d/.test(l)).map((l) => Number(/^\s*(\d+)(?:[.)]?[\s;|]|,\s*\d+[.,]\d)/.exec(l)?.[1]));
  return first.length > 2 && first[0] <= 1 && first.every((n, i) => n === first[0] + i);
}

export function readSpectra(text: string): ReadResult {
  const f = detectSpectrumFormat(text);
  if (f === 'mgf') return readMgf(text);
  if (f === 'msp') return readMsp(text);
  throw new Error('No MGF or MSP records found.');
}

/* ----------------------------------------------------------------- write */

const ACTION_NOTE = 'LipidCAT';

/** One DB spectrum as an MSP or MGF record. Same fields as the released libraries. */
export function writeSpectrum(db: Db, i: number, format: 'msp' | 'mgf'): string {
  const { spec, feat, comp, vocab, strings } = db;
  const f = spec.feat[i];
  const c = feat.comp[f];
  const p = peaksOf(db, 'db', i);
  const name = strings[comp.name[c]] || 'Unknown';
  const title = `${spec.id[i]} | ${feat.id[f]} | ${name}`;
  const pol = feat.pol[f] === 0 ? 'Positive' : 'Negative';
  const s = comp.structure[c];
  const smiles = s >= 0 ? db.structures.smiles[s] : '';
  const key = s >= 0 ? db.structures.inchikey[s] : '';
  const formula = strings[comp.formula[c]];
  const inst = vocab.instruments[spec.inst[i]];
  const ce = vocab.energies[spec.ce[i]];
  const containers = vocab.containers.filter((_, k) => feat.cont[f] & (1 << k)).join(',');
  const info: [string, string][] = [
    ['VERSION', db.version],
    ['QUALITY_GRADE', vocab.grades[feat.grade[f]]],
    ['QUALITY', vocab.tiers[spec.tier[i]]],
    ['SCHYMANSKI_LEVEL', vocab.levels[feat.level[f]]],
    ['ACTION', vocab.actions[feat.action[f]]],
    ['CONTAINERS', containers],
  ];
  const peaks = Array.from(p.mz, (m, k) => `${m.toFixed(5)} ${p.int[k].toFixed(3)}`);
  const lines =
    format === 'msp'
      ? [
          `NAME: ${title}`,
          `PRECURSORMZ: ${feat.mz[f].toFixed(5)}`,
          `PRECURSORTYPE: ${vocab.adducts[feat.adduct[f]]}`,
          `RETENTIONTIME: ${spec.rt[i].toFixed(3)}`,
          `IONMODE: ${pol}`,
          `INSTRUMENT: ${inst}`,
          `COLLISIONENERGY: ${ce}`,
          ...(formula ? [`FORMULA: ${formula}`] : []),
          ...(smiles ? [`SMILES: ${smiles}`, `INCHIKEY: ${key}`] : []),
          `COMMENT: SOURCE=${ACTION_NOTE};${info.map(([k, v]) => `${k}=${v}`).join(';')}`,
          `Num Peaks: ${peaks.length}`,
          ...peaks,
          '',
        ]
      : [
          'BEGIN IONS',
          `TITLE=${title}`,
          `PEPMASS=${feat.mz[f].toFixed(5)}`,
          `CHARGE=${feat.z[f]}${feat.pol[f] === 0 ? '+' : '-'}`,
          `RTINSECONDS=${(spec.rt[i] * 60).toFixed(2)}`,
          `IONMODE=${pol}`,
          `ADDUCT=${vocab.adducts[feat.adduct[f]]}`,
          `SPECTRUMID=${spec.id[i]}`,
          `FEATURE_ID=${feat.id[f]}`,
          `INSTRUMENT=${inst}`,
          `COLLISION_ENERGY=${ce}`,
          ...info.map(([k, v]) => `${k}=${v}`),
          ...(formula ? [`FORMULA=${formula}`] : []),
          ...(smiles ? [`SMILES=${smiles}`, `INCHIKEY=${key}`] : []),
          ...peaks,
          'END IONS',
          '',
        ];
  return lines.join('\n');
}
