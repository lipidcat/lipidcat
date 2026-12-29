import type { ColumnMap, Pol, RtUnit } from './types';

/** A feature table. Raw records are kept, so exports leave the user's columns untouched. */
export interface ParsedTable {
  format: string;
  delimiter: string;
  /** lines above the header (e.g. MS-DIAL writes 4) */
  preamble: string[];
  header: string;
  columns: string[];
  records: string[];
  guess: ColumnMap;
  /** unit of the guessed RT column */
  rtUnit: RtUnit;
  /** the unit each column would have as RT */
  units: RtUnit[];
  /** null = the table does not state it */
  pol: Pol | null;
  /** it holds ions of both polarities */
  mixed: boolean;
  /** decimal sign of the numbers */
  decimal: '.' | ',';
}

const norm = (s: string) => s.trim().replace(/^﻿/, '').toLowerCase().replace(/\s+/g, ' ');

/** Split text into records. In CSV a quoted field may contain line breaks; in TSV it may not. */
export function splitRecords(text: string, delimiter: string): string[] {
  const body = text.charCodeAt(0) === 0xfeff ? text.slice(1) : text;
  if (delimiter === '\t' || !body.includes('"')) return body.split(/\r\n|\n|\r/).filter((l) => l.trim() !== '');
  const out: string[] = [];
  const split = delimiter.charCodeAt(0);
  let start = 0;
  let quoted = false;
  // a quote only counts at the start of a field, as in splitFields
  let blank = true;
  for (let i = 0; i < body.length; i++) {
    const c = body.charCodeAt(i);
    if (quoted) {
      if (c !== 34) continue;
      if (body.charCodeAt(i + 1) === 34) i++;
      else quoted = false;
    } else if (c === 34 && blank) {
      quoted = true;
      blank = false;
    } else if (c === 10 || c === 13) {
      const line = body.slice(start, i);
      if (line.trim() !== '') out.push(line);
      if (c === 13 && body.charCodeAt(i + 1) === 10) i++;
      start = i + 1;
      blank = true;
    } else if (c === split) blank = true;
    else if (c !== 32) blank = false;
  }
  const last = body.slice(start);
  if (last.trim() !== '') out.push(last);
  return out;
}

export function splitFields(record: string, delimiter: string): string[] {
  if (delimiter === '\t' || !record.includes('"')) {
    return record.split(delimiter).map((f) => {
      const t = f.trim();
      return t.length > 1 && t.startsWith('"') && t.endsWith('"') ? t.slice(1, -1).replace(/""/g, '"') : t;
    });
  }
  const out: string[] = [];
  let field = '';
  let quoted = false;
  for (let i = 0; i < record.length; i++) {
    const c = record[i];
    if (quoted) {
      if (c === '"' && record[i + 1] === '"') {
        field += '"';
        i++;
      } else if (c === '"') quoted = false;
      else field += c;
    } else if (c === '"' && field.trim() === '') {
      quoted = true;
      field = '';
    } else if (c === delimiter) {
      out.push(field.trim());
      field = '';
    } else field += c;
  }
  out.push(field.trim());
  return out;
}

/** French, Nordic and Swiss numbers separate thousands by a space that does not break the line, or by an apostrophe. */
export const joinThousands = (s: string) =>
  s.replace(/(^|\.\d+,|[^\d.,\u00a0\u2009\u202f'\u2019])(\d{1,3}(?:[\u00a0\u2009\u202f'\u2019]\d{3})+)(?!\d)/g, (_, before: string, n: string) => before + n.replace(/\D/g, ''));

/** Accepts 1283.2654, 1283,2654, 1,283.2654, 1.283,2654 and 1,23E+05. Empty or text gives NaN. */
export function parseNumber(s: string | undefined): number {
  const cell = s?.trim();
  if (!cell) return NaN;
  const n = Number(cell);
  if (!Number.isNaN(n)) return n;
  const t = joinThousands(cell);
  if (/^-?(\d+|\d{1,3}(\.\d{3})+),\d+(e[+-]?\d+)?$/i.test(t)) return Number(t.replace(/\./g, '').replace(',', '.'));
  if (/^-?\d{1,3}(,\d{3})+\.\d+$/.test(t)) return Number(t.replace(/,/g, ''));
  return Number(t);
}

const DELIMITERS = ['\t', ',', ';'];

/**
 * The header is a line that names an m/z column above a line with a number in it. Looking for both
 * settles the delimiter too: "1;300,2019;1,08" has as many commas as semicolons.
 */
function findHeader(text: string): { delimiter: string; row: number } | null {
  let best: { delimiter: string; row: number } | null = null;
  let most = 1;
  for (const delimiter of DELIMITERS) {
    const top = splitRecords(text.slice(0, 2_000_000), delimiter).slice(0, 201);
    for (let i = 0; i + 1 < top.length; i++) {
      const cells = splitFields(top[i], delimiter);
      if (cells.length <= most) continue;
      const mz = findColumn(cells.map(norm), 'mz');
      if (mz < 0 || (i > 20 && cells.slice(0, mz).some((c) => Number.isFinite(parseNumber(c))))) continue;
      const next = splitFields(top[i + 1], delimiter);
      if (parseNumber(next[mz + (hasRowNames(cells, [next]) ? 1 : 0)]) > 0) {
        best = { delimiter, row: i };
        most = cells.length;
      }
    }
  }
  return best;
}

/**
 * A row has one cell more than the header. If an m/z stands below its own name, and that column is the first
 * one or follows a number or a name, then the last column has no name and not the first.
 */
export const lastHasNoName = (header: string[], row: string[], mz: number) =>
  /^\d{2,}[.,]\d+$/.test(row[mz] ?? '') && row[mz] !== row[mz + 1] &&
  (mz === 0 || /^(#|n[or]\.?|(.* )?id|index|peak|name|formula)$/i.test(header[mz - 1].trim()));

/** R's write.table() writes row names without a header: every row has one cell more than the header. */
const hasRowNames = (header: string[], rows: string[][]) =>
  rows.length > 0 && rows.every((r) => r.length === header.length + 1) && rows.some((r) => r[header.length] !== '') &&
  !lastHasNoName(header, rows[0], findColumn(header.map(norm), 'mz'));

/** For files without a recognised header */
function detectDelimiter(text: string): string {
  const lines = text.slice(0, 200_000).split(/\r\n|\n|\r/, 30).filter((l) => l.trim());
  // "1;647,4590;12,51": the comma is the decimal sign
  const decimalComma = lines.some((l) => /;.*,|,.*;/.test(l) && l.split(';').every((c) => !c.includes(',') || /^\s*-?\d[\d.]*,\d+\s*$/.test(c)));
  let best = ',';
  let bestScore = 0;
  for (const d of DELIMITERS) {
    if (d === ',' && decimalComma) continue;
    const counts = lines.map((l) => splitFields(l, d).length).sort((a, b) => a - b);
    const median = counts[counts.length >> 1] ?? 0;
    if (median > bestScore) {
      best = d;
      bestScore = median;
    }
  }
  return best;
}

/** Patterns are tried in order; the first column that fits wins. */
const PATTERNS: Record<keyof ColumnMap, RegExp[]> = {
  mz: [
    /^average mz$/, /^row m\/z$/, /^mzmed$/, /^(m\/z|mz|m\.z\.?)$/, /^(obs|observed|exp|experimental|measured|precursor)[ _.-]*(m\/z|mz)$/,
    /^(?!.*(ref|theo|calc|delta|error|range|min$|max$|match|simil|diff|fwhm)).*(m\/z|\bmz\b)/,
  ],
  rt: [
    /^average rt ?\(min\)$/, /^row retention time/, /^rtmed$/, /^(rt|r\.t\.|tr)$/, /^(rt|retention[ _]?time|ret\.? ?time)[ _]*[[(]?(min|minutes|s|sec|seconds)?[\])]?$/,
    /^(?!.*(ref|range|min$|max$|match|simil|diff|delta|error|index|fwhm)).*(retention|\brt\b)/,
  ],
  ms2: [/^(ms\/ms|msms|ms2|ms\^2) ?spectrum$/, /^(ms\/ms|msms|ms2)[ _]?(peaks|spectra|fragments)?$/],
  name: [
    /^metabolite name$/, /^accepted description$/, /^(compound|lipid|metabolite|feature)[ _]?name$/, /^(name|lipid|lipidion|identity|identification|annotation|compound|metabolite)$/,
    /^row identity \(main id\)$/, /compound_name$/,
  ],
  adduct: [/^adduct( type| ion| name)?s?$/, /^(ion|adduct).*(adduct|type)$/, /^(reference|best) ion$/],
  id: [/^alignment id$/, /^row id$/, /^(id|feature[ _]?id|featureid|feature|peak[ _]?id|compound id|index|no\.?|#)$/, /^$/, /^compound$/],
};

function findColumn(cols: string[], key: keyof ColumnMap, taken: number[] = []): number {
  for (const re of PATTERNS[key]) {
    const i = cols.findIndex((c, k) => !taken.includes(k) && re.test(c));
    if (i >= 0) return i;
  }
  return -1;
}

function detectFormat(cols: string[]): string {
  const has = (re: RegExp) => cols.some((c) => re.test(c));
  if (has(/^alignment id$/) && has(/^average mz$/)) return 'MS-DIAL';
  if (has(/^row m\/z$/) || (has(/^mz$/) && has(/^(rt_range:min|mz_range:min|area)$/))) return 'MZmine';
  if (has(/^mzmed$/)) return 'XCMS';
  if (has(/^neutral mass \(da\)$/)) return 'Progenesis QI';
  if (has(/^calc\. mw$/)) return 'Compound Discoverer';
  return 'Table';
}

export function parseTable(text: string): ParsedTable {
  if (/^(BEGIN IONS|NAME:)/im.test(text.slice(0, 2000))) throw new Error('This is a spectrum file. Use Spectrum Search.');
  const found = findHeader(text);
  const delimiter = found?.delimiter ?? detectDelimiter(text);
  const all = splitRecords(text, delimiter);
  if (all.length < 2) throw new Error('No rows found in this file.');

  let h = found?.row ?? all.slice(0, 20).findIndex((r) => {
    const cells = splitFields(r, delimiter);
    const mz = findColumn(cells.map(norm), 'mz');
    // numbers in front of it or right behind it: a row of data, and its "m/z" is a comment or a part of a name
    return mz >= 0 && ![...cells.slice(0, mz), cells[mz + 1] ?? ''].some((c) => Number.isFinite(parseNumber(c)));
  });
  const headerless = h < 0 && splitFields(all[0], delimiter).some((v) => Number.isFinite(parseNumber(v)));
  if (h < 0) h = 0;
  const records = headerless ? all : all.slice(h + 1);
  if (!records.length) throw new Error('No rows found in this file.');
  const sample = records.slice(0, 4000).map((r) => splitFields(r, delimiter));
  const first = splitFields(all[h], delimiter);
  const rowNames = !headerless && hasRowNames(first, sample);
  if (rowNames) first.unshift('');
  const columns = headerless ? first.map((_, i) => `Column ${i + 1}`) : first.map((c, i) => c || (i === 0 ? 'ID' : `Column ${i + 1}`));

  const cols = first.map(norm);
  const none: ColumnMap = { mz: -1, rt: -1, ms2: -1, name: -1, adduct: -1, id: -1 };
  const guess = headerless ? none : { ...none };
  if (!headerless) {
    guess.mz = findColumn(cols, 'mz');
    guess.rt = findColumn(cols, 'rt', [guess.mz]);
    guess.name = findColumn(cols, 'name', [guess.mz, guess.rt]);
    guess.adduct = findColumn(cols, 'adduct', [guess.name]);
    guess.id = findColumn(cols, 'id', [guess.mz, guess.rt, guess.name]);
    guess.ms2 = findColumn(cols, 'ms2');
    // m/z values have decimals. If most have none, the column holds something else: ask the user.
    const mz = sample.map((r) => parseNumber(r[guess.mz]));
    if (mz.filter((x) => x > 0 && x % 1 !== 0).length < mz.length / 2) guess.mz = -1;
    // a name column that holds only labels (Progenesis "Compound") is the ID
    if (guess.id < 0 && guess.name >= 0 && !records.some((r) => isNamed(splitFields(r, delimiter)[guess.name]))) {
      guess.id = guess.name;
      guess.name = -1;
    }
  }
  if (guess.ms2 >= 0 && !sample.some((r) => parseInlinePeaks(r[guess.ms2]).length > 0)) guess.ms2 = -1;

  // tables can be sorted by RT, so look at rows from start to end
  const every = Math.ceil(records.length / 1000);
  const spread = records.filter((_, i) => i % every === 0).map((r) => splitFields(r, delimiter));
  const units = columns.map((_, i) => detectUnit(headerless ? '' : cols[i], spread.map((r) => parseNumber(r[i]))));

  return {
    format: detectFormat(cols),
    delimiter,
    preamble: headerless ? [] : all.slice(0, h),
    header: headerless ? '' : (rowNames ? delimiter : '') + all[h],
    columns,
    records,
    guess,
    rtUnit: units[guess.rt] ?? 'min',
    units,
    // merged tables often list one polarity after the other
    ...detectPolarity([...sample, ...spread].map((r) => polarityOfAdduct(r[guess.adduct]))),
    decimal: detectDecimal(sample.slice(0, 50).flatMap((r) => (guess.mz >= 0 ? [r[guess.mz] ?? ''] : r))),
  };
}

/** "12,345" can also be a number with thousands. Such cells count only if there are no clear ones. */
function detectDecimal(cells: string[]): '.' | ',' {
  const count = (re: RegExp) => cells.filter((v) => re.test(v)).length;
  const clear = count(/^-?\d[\d.]*,(\d{1,2}|\d{4,})$/) - count(/^-?\d[\d,]*\.(\d{1,2}|\d{4,})$/);
  return (clear || count(/^-?\d[\d.]*,\d{3}$/) - count(/^-?\d[\d,]*\.\d{3}$/)) > 0 ? ',' : '.';
}

function detectUnit(header: string, values: number[]): RtUnit {
  if (/\bmin(utes)?\b/.test(header) && !/^rtmin$/.test(header)) return 'min';
  if (/\b(s|sec|secs|second|seconds)\b/.test(header)) return 's';
  const v = values.filter((x) => Number.isFinite(x)).sort((a, b) => a - b);
  // LC runs are rarely longer than 60 min, so a high RT must be seconds
  return v.length && v[Math.floor(v.length * 0.95)] > 60 ? 's' : 'min';
}

/** "[M+H]+", "[M+2H]2+", "[M-H]-1". Other text states no polarity. */
export const polarityOfAdduct = (adduct = ''): Pol | null => (/\]\d*\+/.test(adduct) ? 0 : /\]\d*-/.test(adduct) ? 1 : null);

function detectPolarity(rows: (Pol | null)[]): Pick<ParsedTable, 'pol' | 'mixed'> {
  const pos = rows.filter((p) => p === 0).length;
  const neg = rows.filter((p) => p === 1).length;
  return { pol: pos + neg ? (pos >= neg ? 0 : 1) : null, mixed: pos > 0 && neg > 0 };
}

/** "mz:int mz:int ..." as written by MS-DIAL, or "mz:int, mz:int". Returns a flat [mz, int, mz, int, ...] list. */
export function parseInlinePeaks(s: string | undefined): number[] {
  if (!s || !s.includes(':')) return [];
  // "57,0702:12 97,1012:80": the comma is the decimal sign
  if (/(^|[\s;|])\d+,\d+:/.test(s)) s = s.replace(/(\d),(?=\d)/g, '$1.');
  const out: number[] = [];
  for (const part of s.trim().split(/[\s;|]+|,\s*(?=\d[\d.]*:|$)/)) {
    const k = part.indexOf(':');
    if (k < 1) continue;
    const m = Number(part.slice(0, k));
    const v = Number(part.slice(k + 1));
    if (m > 0 && v > 0) out.push(m, v);
  }
  return out;
}

const NO_NAME = /^(unknown.*|#?n\/?a|nan|none|null|-+|\?+|unsettled|unassigned|unidentified|no (name|match|hit)|not (identified|found))$/i;
/** Labels built from m/z, RT or a running number: 1.08_300.2019m/z (Progenesis), M300T65 (XCMS), 299.19@1.08, FT0001, Peak 12 */
const LABEL = /^((x|f|ft|id|peak|feature|compound)?[ _-]*\d+(\.\d+)?([_@/|]\d+(\.\d+)?)?\s*(m\/z|n)?|m\d+(\.\d+)?t\d+(\.\d+)?(_\d+)?)$/i;

/** Did the user identify this row? */
export function isNamed(s: string | undefined): boolean {
  const t = (s ?? '').trim();
  return t !== '' && !NO_NAME.test(t) && !LABEL.test(t);
}

/** Excel needs a byte order mark to read special characters. Without them it is left out, because R reads it as text. */
export const withBom = (text: string) => (/[\u0080-\uffff]/.test(text) ? `\uFEFF${text}` : text);

/** Quote one CSV/TSV field if needed. */
export function quoteField(v: string | number, delimiter: string): string {
  const s = String(v);
  if (delimiter === '\t') return s.replace(/[\t\r\n]+/g, ' ');
  return /["\r\n]/.test(s) || s.includes(delimiter) ? `"${s.replace(/"/g, '""')}"` : s;
}
