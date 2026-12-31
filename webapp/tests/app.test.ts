import path from 'node:path';
import { describe, expect, it, vi } from 'vitest';
import { counts, exportTable, readColumns, screen } from '../src/engine/screen';
import { parseTable } from '../src/engine/table';
import { ACTION, EVIDENCE, GRADE_D, REASON, VERDICTS, type ScreenOptions } from '../src/engine/types';
import { exampleTable } from '../src/lib/example';
import { cosineText } from '../src/lib/format';
import { PAPER, paperNumber, REASON_TEXT, sourceLabel, unitLabel } from '../src/lib/labels';
import { filterFeatures, NO_FILTERS, parseQuery, searchOnly, sortFeatures, type Filters } from '../src/lib/query';
import { screeningReport } from '../src/lib/report';
import { ticks } from '../src/lib/scale';
import { loadLibrary, readCsv, ROOT } from './helpers';

const lib = loadLibrary();
const { db } = lib;
const table = readCsv(path.join(ROOT, 'ref_db/tables/features.csv'));
const find = (f: Partial<Filters>) => filterFeatures(db, { ...NO_FILTERS, ...f }).rows;

describe('database page', () => {
  it('reads the search text', () => {
    expect(parseQuery('  ', 10).kind).toBe('none');
    expect(parseQuery('663.4537', 5)).toEqual({ kind: 'mz', mz: 663.4537, ppm: 5 });
    expect(parseQuery('663,4537', 5)).toEqual({ kind: 'mz', mz: 663.4537, ppm: 5 });
    expect(parseQuery('663', 5).kind).toBe('nominal');
    expect(parseQuery('lcat_e_pos_0627', 5)).toEqual({ kind: 'id', id: 'LCAT_E_POS_0627' });
    expect(parseQuery('Irgafos 168', 5)).toEqual({ kind: 'text', words: ['irgafos', '168'] });
  });

  it('filters give the same numbers as the published table', () => {
    const primary = table.filter((r) => r.quality_grade !== 'D');
    expect(find({}).length).toBe(primary.length);
    expect(find({ ms1: true }).length).toBe(table.length);
    expect(find({ pol: 1 }).length).toBe(primary.filter((r) => r.polarity === 'Neg').length);
    db.vocab.containers.forEach((c, container) => {
      expect(find({ containers: [container] }).length).toBe(primary.filter((r) => r.containers_list.split(';').includes(c)).length);
    });
    // multi-select containers (OR) and 2+ containers preset
    const c0 = db.vocab.containers[0];
    const c1 = db.vocab.containers[1];
    expect(find({ containers: [0, 1] }).length).toBe(
      primary.filter((r) => {
        const list = r.containers_list.split(';');
        return list.includes(c0) || list.includes(c1);
      }).length,
    );
    expect(find({ containers: [-2] }).length).toBe(primary.filter((r) => Number(r.n_containers) > 1).length);
    db.vocab.actions.forEach((a, type) => {
      expect(find({ types: [type] }).length).toBe(primary.filter((r) => r.recommended_action === a).length);
    });
    // multi-select types (OR)
    expect(find({ types: [0, 3] }).length).toBe(
      primary.filter((r) => r.recommended_action === db.vocab.actions[0] || r.recommended_action === db.vocab.actions[3]).length,
    );
    // multi-select classes, levels, grades (including Grade D auto-showing MS1-only), platforms
    expect(find({ cats: [0, 1] }).length).toBe(find({ cats: [0] }).length + find({ cats: [1] }).length);
    expect(find({ levels: [0, 1] }).length).toBe(find({ levels: [0] }).length + find({ levels: [1] }).length);
    const d = find({ grades: [GRADE_D] });
    expect(d.length).toBe(table.length - primary.length);
    expect(find({ grades: [0, GRADE_D] }).length).toBe(find({ grades: [0] }).length + d.length);
    expect(find({ platforms: [0, 1] }).length).toBeGreaterThanOrEqual(Math.max(find({ platforms: [0] }).length, find({ platforms: [1] }).length));
  });

  it('searches by m/z, nominal mass, name, formula and ID', () => {
    const f = db.feat.id.indexOf('LCAT_E_POS_0627');
    expect([...find({ q: String(db.feat.mz[f]) })]).toContain(f);
    expect([...find({ q: '182' })]).toContain(f);
    expect([...find({ q: 'dicyclohexylamine' })]).toContain(f);
    expect([...find({ q: 'c12h23n' })]).toContain(f);
    expect([...find({ q: 'LCAT_E_POS_0627' })]).toEqual([f]);
    // an exact ID is found although it has no MS/MS
    const ms1 = db.feat.grade.indexOf(GRADE_D);
    expect([...find({ q: db.feat.id[ms1] })]).toEqual([ms1]);
    expect(find({ q: 'no such thing' }).length).toBe(0);
  });

  it('sorts: closest m/z first, empty names last in both directions', () => {
    const q = parseQuery('663.4537', 20);
    const near = sortFeatures(db, find({ q: '663.4537', ppm: 20 }), { key: 'best', desc: false }, q);
    const off = [...near].map((f) => Math.abs(db.feat.mz[f] - 663.4537));
    expect(off.length).toBeGreaterThan(0);
    expect(off).toEqual([...off].sort((a, b) => a - b));
    for (const desc of [false, true]) {
      const names = [...sortFeatures(db, find({}), { key: 'name', desc }, { kind: 'none' })].map((f) => db.strings[db.comp.short[db.feat.comp[f]]]);
      const first = names.indexOf('');
      expect(first).toBeGreaterThan(0);
      expect(names.slice(first).every((n) => n === '')).toBe(true);
    }
  });

  it('standards of an entry: same ion, same RT, isotope peaks are marked', async () => {
    vi.stubGlobal('location', { hash: '' });
    vi.stubGlobal('window', { addEventListener() {} });
    const { spectrumLabel, standardsOf } = await import('../src/lib/features');
    vi.unstubAllGlobals();
    let shown = 0;
    for (let f = 0; f < db.feat.id.length; f++) {
      for (const s of standardsOf(db, f)) {
        shown++;
        const isotope = Number(/ · M\+([12])$/.exec(spectrumLabel(db, s))?.[1] ?? 0);
        expect(isotope > 0).toBe(db.strings[db.std.iso[s.index]] !== 'M0');
        expect(Math.abs(db.std.mz[s.index] - db.feat.mz[f] - isotope), db.feat.id[f]).toBeLessThan(0.03);
      }
    }
    expect(shown).toBeGreaterThan(10);
  });

  it('an entry hidden by a filter is still found by the search alone', () => {
    const o: Filters = { ...NO_FILTERS, q: 'dicyclohexylamine', types: [ACTION.lipid], pol: 1 };
    expect(filterFeatures(db, o).rows.length).toBe(0);
    expect([...filterFeatures(db, searchOnly(o)).rows]).toContain(db.feat.id.indexOf('LCAT_E_POS_0627'));
  });

  it('spectra of one entry can be told apart', async () => {
    vi.stubGlobal('location', { hash: '' });
    vi.stubGlobal('window', { addEventListener() {} });
    const { spectraOf, spectrumLabels, standardsOf } = await import('../src/lib/features');
    vi.unstubAllGlobals();
    let numbered = 0;
    for (let f = 0; f < db.feat.id.length; f++) {
      const labels = [...spectrumLabels(db, [...spectraOf(db, f), ...standardsOf(db, f)]).values()];
      expect(new Set(labels).size, db.feat.id[f]).toBe(labels.length);
      if (labels.some((l) => l.endsWith(' (2)'))) numbered++;
    }
    expect(numbered).toBeGreaterThan(100);
  });

  it('sources and repeating units are shown in plain words', () => {
    const labels = db.vocab.sources.map(sourceLabel);
    expect(labels.filter((l) => l !== PAPER && /[_\d]|level|tier/i.test(l))).toEqual([]);
    expect(sourceLabel('Unannotated')).toBe('');
    expect(db.vocab.sources.filter((s) => sourceLabel(s) === '').every((s) => s === '' || s === 'Unannotated')).toBe(true);
    // one mass, one name
    const byMass = new Map<string, Set<string>>();
    for (const s of new Set(db.comp.step.map((i) => db.strings[i]))) {
      const mass = Number(/\((.*)\)/.exec(s)?.[1] ?? 0).toFixed(2);
      byMass.set(mass, (byMass.get(mass) ?? new Set()).add(unitLabel(s)));
    }
    expect(byMass.size).toBeGreaterThan(4);
    expect([...byMass.values()].every((names) => names.size === 1)).toBe(true);
  });

  it('numbers of the first list are those of the paper', () => {
    expect(['P0072', 'G0001', 'P0001;P0007', 'S22_FA16_0'].map(paperNumber)).toEqual(['No. 72', 'No. 753', 'No. 1, 7', 'Table S22']);
    const codes = new Set(db.feat.paper.map((i) => db.strings[i]).filter(Boolean));
    expect(codes.size).toBeGreaterThan(200);
    for (const c of codes) expect(paperNumber(c), c).toMatch(/^(No\. \d+(, \d+)*|Table S\d+)$/);
  });

  it('a cosine below the limit is never shown as the limit', () => {
    expect([0.697, 0.699999, 0.7, Math.fround(0.7), 0.7003, 0.694, 0.99999, NaN].map(cosineText)).toEqual(['0.69', '0.69', '0.70', '0.70', '0.70', '0.69', '1.00', '–']);
  });

  it('every reason has its text', () => {
    expect(REASON_TEXT.length).toBe(Object.keys(REASON).length);
  });

  it('axis values are round and inside the range', () => {
    expect(ticks(0, 1500, 4).values).toEqual([0, 500, 1000, 1500]);
    expect(ticks(0, 970, 4).values).toEqual([0, 200, 400, 600, 800]);
    expect(ticks(3, 3, 4).values).toEqual([3]);
    const t = ticks(646.02, 646.09, 5);
    expect(t.values.every((v) => v >= 646.02 && v <= 646.09)).toBe(true);
    expect(t.digits).toBe(2);
  });
});

describe('example table', () => {
  const text = exampleTable(db);
  const t = parseTable(text);
  const cols = readColumns(t, { columns: t.guess });
  const options: ScreenOptions = { columns: t.guess, pol: 0, ppm: 10, containers: 0 };

  it('is always the same and is read without help', () => {
    expect(exampleTable(db)).toBe(text);
    expect(t.format).toBe('MS-DIAL');
    expect(Object.values(t.guess).every((c) => c >= 0)).toBe(true);
    expect(t.pol).toBe(0);
  });

  it('RT-free screening removes/flags MS/MS matches and never removes MS1-only rows', async () => {
    const r = await screen(lib, cols, options);
    const c = counts(r);
    expect(c.keep + c.review + c.flag + c.remove).toBe(t.records.length);
    expect(c.remove).toBeGreaterThan(0);
    expect(c.flag).toBeGreaterThan(0);
    expect(c.review).toBeGreaterThan(0);
    expect(c.keep).toBeGreaterThan(0);
    let added = 0;
    let caught = 0;
    for (let i = 0; i < r.rows; i++) {
      const verdict = VERDICTS[r.verdict[i]];
      if (r.name[i] === 'Unknown') {
        added++;
        if (verdict !== 'keep') caught++;
      } else {
        // named lipids are never removed
        expect(verdict).not.toBe('remove');
      }
      if (verdict === 'remove') {
        expect(r.evidence[i]).toBe(EVIDENCE.msms);
        expect(r.matched[i]).toBeGreaterThan(0);
        expect(db.feat.action[r.feat[i]]).not.toBe(ACTION.lipid);
      }
      if (r.evidence[i] !== EVIDENCE.msms) {
        expect(verdict).not.toBe('remove');
        if (Number.isNaN(r.cosine[i])) expect(r.matched[i]).toBe(0);
      }
    }
    expect(added).toBe(100);
    expect(caught).toBe(added);
  });

  it('report and cleaned table agree with the result and stay RT-free', async () => {
    const r = await screen(lib, cols, options);
    const c = counts(r);
    const html = screeningReport(db, '<img src=x>.csv', options, r, new Date(2026, 11, 22, 23, 30));
    expect(html).not.toContain('<img');
    expect(html).not.toContain('Δ RT');
    expect(html).toContain('RT-free');
    expect(html).toContain('2026-12-22');
    expect((html.match(/<tr>/g) ?? []).length).toBe(c.remove + c.flag + c.review + [c.remove, c.flag, c.review].filter(Boolean).length);
    const exported = exportTable(lib, t, r, true);
    expect(exported).not.toContain('LipidCAT_dRT_min');
    const cleaned = parseTable(exported);
    expect(cleaned.records.length).toBe(t.records.length - c.remove);
    expect(cleaned.columns.slice(0, t.columns.length)).toEqual(t.columns);
    expect(r.reason.some((x) => x === REASON.noMz)).toBe(false);
  });
});
