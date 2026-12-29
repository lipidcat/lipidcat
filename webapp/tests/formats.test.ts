import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { peaksOf } from '../src/engine/bundle';
import { findAnchors } from '../src/engine/rt';
import { evidenceText, exportTable, readColumns, screen, spectraByRow } from '../src/engine/screen';
import { searchOne } from '../src/engine/search';
import { detectSpectrumFormat, intensityColumn, readMgf, readMsp, readPeakList, writeSpectrum } from '../src/engine/spectra-io';
import { isNamed, parseInlinePeaks, parseNumber, parseTable, splitFields, splitRecords, withBom } from '../src/engine/table';
import { readText } from '../src/engine/text';
import { ACTION, EVIDENCE, REASON, VERDICTS, type ScreenOptions } from '../src/engine/types';
import { loadLibrary, localFile, ROOT } from './helpers';

const lib = loadLibrary();
const { db } = lib;

const MSDIAL = [
  '\t\t\t\t\tClass\tSample',
  '\t\t\t\t\tFile type\tSample',
  '\t\t\t\t\tInjection order\t1',
  '\t\t\t\t\tBatch ID\t1',
  'Alignment ID\tAverage Rt(min)\tAverage Mz\tMetabolite name\tAdduct type\tMS/MS spectrum\tS1',
  '0\t1.52\t283.2654\tUnknown\t[M+H]+\t57.07:120 97.10:80\t1000',
  '1\t13.81\t663.4537\tPC 34:1; "x"\t[M+H]+\t\t2000',
].join('\n');

describe('feature tables', () => {
  it('MS-DIAL: header on line 5, MS/MS column, preamble kept', () => {
    const t = parseTable(MSDIAL);
    expect(t.format).toBe('MS-DIAL');
    expect(t.preamble.length).toBe(4);
    expect(t.records.length).toBe(2);
    expect(t.guess).toEqual({ id: 0, rt: 1, mz: 2, name: 3, adduct: 4, ms2: 5 });
    expect([t.rtUnit, t.pol]).toEqual(['min', 0]);
    const c = readColumns(t, { columns: t.guess, rtUnit: 'min' });
    expect(c.ms2.map((x) => x.map((p) => [...p.mz]))).toEqual([[[57.07, 97.1]], []]);
  });

  it('MZmine 2 and 3, XCMS, Compound Discoverer', () => {
    const a = parseTable('row ID,row m/z,row retention time,row identity (main ID),S1.mzML Peak area\n1,283.2654,1.52,,5\n');
    expect([a.format, a.columns[a.guess.mz], a.columns[a.guess.rt], a.columns[a.guess.id]]).toEqual(['MZmine', 'row m/z', 'row retention time', 'row ID']);
    const b = parseTable('id,area,mz,mz_range:min,mz_range:max,rt,rt_range:min,rt_range:max,charge\n1,5,283.2654,283.2,283.3,1.52,1.4,1.6,1\n');
    expect([b.format, b.columns[b.guess.mz], b.columns[b.guess.rt]]).toEqual(['MZmine', 'mz', 'rt']);
    const c = parseTable('"","mzmed","mzmin","mzmax","rtmed","rtmin","rtmax"\n"FT1",283.2654,283.2,283.3,91.2,90,92\n');
    expect([c.format, c.columns[c.guess.mz], c.columns[c.guess.rt], c.rtUnit]).toEqual(['XCMS', 'mzmed', 'rtmed', 's']);
    const d = parseTable('Name,Formula,Calc. MW,m/z,RT [min]\nX,,282.25,283.2654,1.5\n');
    expect([d.format, d.columns[d.guess.mz], d.columns[d.guess.rt], d.columns[d.guess.name]]).toEqual(['Compound Discoverer', 'm/z', 'RT [min]', 'Name']);
  });

  it('semicolons with decimal commas, RT in seconds, negative mode', () => {
    const t = parseTable('ID;m/z;RT;Adduct\n1;283,2643;465,2;[M-H]-\n2;255,2330;377;[M-H]-\n');
    const c = readColumns(t, { columns: t.guess, rtUnit: t.rtUnit });
    expect([t.delimiter, t.rtUnit, t.pol]).toEqual([';', 's', 1]);
    expect([...c.mz]).toEqual([283.2643, 255.233]);
    expect(c.rt[0]).toBeCloseTo(7.7533, 4);
  });

  it('semicolons are found even if the rows hold as many commas', () => {
    const t = parseTable('ID;m/z;RT (min)\n1;300,2019;1,08\n2;283,2654;12,5\n');
    expect([t.delimiter, t.decimal, t.columns, t.guess.mz, t.guess.rt]).toEqual([';', ',', ['ID', 'm/z', 'RT (min)'], 1, 2]);
    expect(parseTable('ID,m/z,RT\n1,300.2019,1.08\n').decimal).toBe('.');
  });

  it('thousands separators do not change the decimal sign of the export', () => {
    const many = '"12,345","23,456","34,567"';
    expect(parseTable(`ID,m/z,RT,S1,S2,S3\n1,235.1702,8.20,${many}\n2,300.2019,2.5,${many}\n`).decimal).toBe('.');
    expect(parseTable(`ID,m/z,RT,S1,S2,S3\n1,"1,235.1702",8.20,${many}\n`).decimal).toBe('.');
    expect(parseTable('ID;m/z;RT;S1;S2;S3\n1;1.235,1702;8,20;12.345;23.456;34.567\n').decimal).toBe(',');
    // the m/z column has an unusual name
    expect(parseTable(`ID,ion,RT,S1,S2,S3\n1,235.1702,8.20,${many}\n`).decimal).toBe('.');
    expect(parseTable('m/z;RT\n235,170;8,205\n').decimal).toBe(',');
  });

  it('R tables with row names but no header for them', () => {
    const text = 'mz\trt\tname\n1\t283.2654\t1.52\tx\n2\t300.2019\t2.5\ty';
    const t = parseTable(text);
    expect([t.columns, t.header]).toEqual([['ID', 'mz', 'rt', 'name'], '\tmz\trt\tname']);
    const c = readColumns(t, { columns: t.guess, rtUnit: t.rtUnit });
    expect([[...c.mz], [...c.rt], c.label]).toEqual([[283.2654, 300.2019], [1.52, 2.5], ['1', '2']]);
    // an empty last cell is only a trailing delimiter
    expect(parseTable('mz,rt\n283.2654,1.52,\n300.2019,2.5,\n').columns).toEqual(['mz', 'rt']);
    // row names that look like an m/z
    for (const id of ['M283.3T457', '283.2654_1.52', '283.2654', '1.1']) {
      const r = parseTable(`mz\trt\tname\n${id}\t283.2654\t1.52\tx\n`);
      expect(readColumns(r, { columns: r.guess, rtUnit: 'min' }).mz[0], id).toBe(283.2654);
    }
  });

  it('a last column without a name does not move the others', () => {
    for (const head of ['ID,m/z,RT (min)', 'Peak,m/z,RT (min)', 'Name,mz,RT']) {
      const t = parseTable(`${head}\n1,283.1750,1.10,20\n2,300.2019,2.5,30\n`);
      const c = readColumns(t, { columns: t.guess, rtUnit: t.rtUnit });
      expect([[...c.mz], [...c.rt]], head).toEqual([[283.175, 300.2019], [1.1, 2.5]]);
    }
  });

  it('semicolons with decimal commas are found without a known header too', () => {
    for (const head of ['ID;Masse;Zeit\n', 'ID;Mass;RT\n;Da;min\n', 'ID;m/z;RT\n;Da;min\n', '']) {
      const t = parseTable(`${head}1;283,1750;1,10\n2;300,2019;2,5\n3;647,4590;12,51\n`);
      expect([t.delimiter, t.columns.length], head).toEqual([';', 3]);
    }
    // semicolons inside a cell of an English table
    expect(parseTable('No,Mass,Time,Clusters,Area\n1,283.1750,1.10,1;2,35\n2,300.2019,2.5,1;2,35\n').delimiter).toBe(',');
  });

  it('"m/z" in a comment is no header, and many lines may stand above the header', () => {
    const rows = Array.from({ length: 30 }, (_, i) => `${i + 1},${(200.1 + i).toFixed(4)},${(1 + i / 10).toFixed(2)},${i === 14 ? 'fragment of m/z 647' : ''}`);
    const t = parseTable(['Feature,Mass,RT,Comment', ...rows].join('\n'));
    expect([t.records.length, t.columns]).toEqual([30, ['Feature', 'Mass', 'RT', 'Comment']]);
    // samples named by numbers are no data
    expect(parseTable('ID,m/z,RT,1,2,3\n,Da,min,,,\n1,283.1750,1.10,5,6,7\n').columns).toEqual(['ID', 'm/z', 'RT', '1', '2', '3']);
    const above = Array.from({ length: 30 }, (_, i) => `#[s${i}]:Sample_${i}.raw`);
    const long = parseTable([...above, 'ID\tm/z\tRT (min)', '1\t283.1750\t1.10', '2\t300.2019\t2.5'].join('\n'));
    expect([long.records.length, long.preamble.length, long.columns]).toEqual([2, 30, ['ID', 'm/z', 'RT (min)']]);
  });

  it('MS/MS column with decimal commas', () => {
    for (const s of ['57.0702:12 97.1012:80', '57,0702:12 97,1012:80', '57,0702:12,0 97,1012:80,0', '57.0702:12, 97.1012:80', '57.0702:12,97.1012:80', '57,0702:12 | 97,1012:80']) {
      expect(parseInlinePeaks(s), s).toEqual([57.0702, 12, 97.1012, 80]);
    }
  });

  it('knows a table with ions of both polarities, also if they are not mixed', () => {
    const rows = (n: number, adduct: string) => Array.from({ length: n }, (_, i) => `${i},${(200.1 + i / 50).toFixed(4)},5,${adduct}`);
    const read = (...parts: string[][]) => parseTable(['ID,m/z,RT,Adduct', ...parts.flat()].join('\n'));
    const states = (t: ReturnType<typeof parseTable>) => [t.pol, t.mixed];
    expect(states(read(rows(20, '[M+H]+')))).toEqual([0, false]);
    expect(states(read(rows(20, '[M-H]-')))).toEqual([1, false]);
    expect(states(read(rows(20, 'unknown')))).toEqual([null, false]);
    expect(states(read(rows(6000, '[M+H]+'), rows(6000, '[M-H]-')))).toEqual([0, true]);
  });

  it('Progenesis: the label is the ID, the accepted description is the name', () => {
    const t = parseTable(
      ',,,,,Raw abundance,,\n,,,,,A,,\nCompound,Neutral mass (Da),m/z,Charge,Retention time (min),S1,Accepted Compound ID,Accepted Description\n' +
        '1.08_300.2019m/z,,300.2019,1,1.08,100,,\n2.11_283.2654m/z,,283.2654,1,2.11,90,HMDB1,Oleamide\n',
    );
    expect(t.format).toBe('Progenesis QI');
    expect([t.guess.id, t.guess.mz, t.guess.rt, t.guess.name].map((i) => t.columns[i])).toEqual(['Compound', 'm/z', 'Retention time (min)', 'Accepted Description']);
    const only = parseTable('Compound,m/z,Retention time (min)\n1.08_300.2019m/z,300.2019,1.08\n');
    expect([only.guess.id, only.guess.name]).toEqual([0, -1]);
    const named = parseTable('Compound,m/z,RT\nOleamide,282.2791,1.08\n');
    expect([named.guess.id, named.guess.name]).toEqual([-1, 0]);
  });

  it('asks for the m/z column instead of guessing wrong', () => {
    expect(parseTable('Mass,RT,Name\n299.1946,1.08,x\n').guess.mz).toBe(-1);
    expect(parseTable('m/z,RT\n300,1.08\n283,2.5\n').guess.mz).toBe(-1);
  });

  it('knows the RT unit of every column, whatever its name is', () => {
    const rows = (rt: (i: number) => number) => Array.from({ length: 5000 }, (_, i) => `${i},${200 + i / 100},${rt(i)}`).join('\n');
    // sorted by RT: the first rows alone look like minutes
    const seconds = parseTable(`Feature,mass_to_charge,time\n${rows((i) => i * 0.24)}`);
    expect([seconds.guess.rt, seconds.units]).toEqual([-1, ['s', 's', 's']]);
    expect(parseTable(`Feature,mass_to_charge,time\n${rows((i) => i * 0.004)}`).units[2]).toBe('min');
    expect(parseTable(rows((i) => i * 0.24)).units[2]).toBe('s');
    // the header wins over the values
    expect(parseTable('m/z,RT (min),RT [s]\n283.26,95,5\n').units.slice(1)).toEqual(['min', 's']);
  });

  it('numbers with thousands separators', () => {
    expect(['1283.2654', '1283,2654', '1,283.2654', '1.283,2654', '-0.5', '', 'x', '1,283,000.5'].map(parseNumber)).toEqual([
      1283.2654, 1283.2654, 1283.2654, 1283.2654, -0.5, NaN, NaN, 1283000.5,
    ]);
    // French, Swiss and German Excel
    expect(['1\u202f283,2654', '1\u00a0283,2654', "1'283.2654", '1,2832654E+03', '1.2832654e3'].map(parseNumber)).toEqual(new Array(5).fill(1283.2654));
  });

  it('quoted fields with commas and line breaks', () => {
    const rec = splitRecords('a,b\r\n"x, ""y""\nz",2\r\n\r\n3,4', ',');
    expect(rec.length).toBe(3);
    expect(splitFields(rec[1], ',')).toEqual(['x, "y"\nz', '2']);
    // a single quote inside a field must not swallow the next lines
    expect(splitRecords('id,name\n1,5" column\n2,"a"\n3,b', ',')).toEqual(['id,name', '1,5" column', '2,"a"', '3,b']);
  });

  it('adds the byte order mark only if there are special characters', () => {
    expect([withBom('a,b'), withBom('α,b')]).toEqual(['a,b', '\uFEFFα,b']);
  });

  it('gives clear messages for wrong files', () => {
    expect(() => parseTable('BEGIN IONS\nPEPMASS=1\nEND IONS')).toThrow(/spectrum file/);
    expect(() => parseTable('m/z,rt\n')).toThrow(/No rows/);
    expect(parseTable('283.26,1.5\n255.2,2.5\n').guess.mz).toBe(-1);
  });

  it('knows which names are real identifications', () => {
    for (const s of ['PC 34:1', 'Erucamide', '12-HETE', '1,3-Dioleoylglycerol', 'C16 Cer', 'M+44', 'F-127']) expect(isNamed(s), s).toBe(s !== 'F-127');
    for (const s of [
      '', 'Unknown', 'Unknown_231', 'null', 'N/A', '#N/A', '--', '?', 'Unassigned', 'not identified', 'No match', '12.5',
      '1.08_300.2019m/z', '0.85_452.2783n', 'M300T65', 'M300T65_2', '299.19@1.08', 'FT0001', 'Peak 12', 'X - 12345',
    ]) expect(isNamed(s), s).toBe(false);
    for (const c of [...db.comp.name, ...db.comp.short]) {
      const s = db.strings[c];
      if (s && !/^unknown/i.test(s)) expect(isNamed(s), s).toBe(true);
    }
  });
});

describe('text files', () => {
  const read = (...bytes: (number[] | Uint8Array | string)[]) => readText(new Blob(bytes.map((b) => (typeof b === 'string' ? b : new Uint8Array(b)))));
  const wide = (s: string, big: boolean) => [...s].flatMap((c) => (big ? [c.charCodeAt(0) >> 8, c.charCodeAt(0) & 255] : [c.charCodeAt(0) & 255, c.charCodeAt(0) >> 8]));

  it('reads what Excel and other programs write', async () => {
    expect(await read('m/z,Größe')).toBe('m/z,Größe');
    expect(await read([0xff, 0xfe], wide('m/z\t1α', false))).toBe('m/z\t1α');
    expect(await read([0xfe, 0xff], wide('m/z\t1α', true))).toBe('m/z\t1α');
    expect(await read('Gr', [0xf6, 0xdf], 'e, ', [0xb1], '5 ', [0xb5], 'L')).toBe('Größe, ±5 µL');
    // 样品,名称 in the Chinese code page
    expect(await read([0xd1, 0xf9, 0xc6, 0xb7], ',', [0xc3, 0xfb, 0xb3, 0xc6])).toBe('样品,名称');
  });

  it('says what to do with other files', async () => {
    await expect(read('PK\u0003\u0004', [0, 0], '[Content_Types].xml')).rejects.toThrow(/Excel/);
    await expect(read([0xd0, 0xcf, 0x11, 0xe0, 0, 0])).rejects.toThrow(/Excel/);
    await expect(read('PK\u0003\u0004', [0, 0], 'table.csv')).rejects.toThrow(/Unpack/);
    await expect(read([0x1f, 0x8b, 8, 0])).rejects.toThrow(/Unpack/);
    await expect(read([1, 0, 2, 0])).rejects.toThrow(/not a text file/);
    await expect(read('')).rejects.toThrow(/empty/);
    await expect(read(' \r\n\n')).rejects.toThrow(/empty/);
  });
});

describe('spectrum files', () => {
  it('peak lists in common notations', () => {
    for (const s of ['57.07 12\n97.1 80', '57.07,12\n97.1,80', '57.07\t12\r\n97.1\t80', '57.07:12 97.1:80', '57.07 12; 97.1 80', 'mz int\n57,07 12\n97,1 80', '57.07;12\n97.1;80', '57.07,12;97.1,80', '57,07;12,0\n97,1;80,0']) {
      const p = readPeakList(s);
      expect([[...p.mz], [...p.int]], s).toEqual([[57.07, 97.1], [12, 80]]);
    }
  });

  it('intensities with thousands commas', () => {
    for (const s of ['57.0702 1,234\n147.1170 12,345\n291.1141 999', '57.0702\t1,234.0\n147.1170\t12,345\n291.1141\t999', 'm/z\tIntensity\n57.0702\t1,234\n147.1170\t12,345\n291.1141\t999', '57.0702,"1,234"\n147.1170,"12,345"\n291.1141,999', '57.0702\t1 234\n147.1170\t12 345\n291.1141\t999']) {
      expect([...readPeakList(s).int], s).toEqual([1234, 12345, 999]);
    }
    // commas between the columns are not thousands
    expect([...readPeakList('57.0702,123,456').int]).toEqual([123]);
    expect([...readPeakList('57,0702 1,234').int]).toEqual([1.234]);
  });

  it('one spectrum in every common notation gives the same peaks', () => {
    const s = peaksOf(db, 'db', db.specStart[db.feat.id.indexOf('LCAT_E_POS_0001')]);
    const mz = Array.from(s.mz, (m) => Number(m.toFixed(4)));
    const int = Array.from(s.int, (v) => Math.max(1, Math.round(v * 12345)));
    expect(mz.length).toBeGreaterThan(20);
    expect(Math.max(...int)).toBeGreaterThan(1e6);
    const write = (n: string, point: string, group: string) => {
      const [whole, part] = n.split('.');
      return whole.replace(/\B(?=(\d{3})+$)/g, group) + (part ? point + part : '');
    };
    let tried = 0;
    const check = (rows: string[], what: string) => {
      const p = readPeakList(rows.join('\n'));
      expect([[...p.mz], [...p.int]], what).toEqual([mz, int]);
      tried++;
    };
    for (const point of ['.', ',']) {
      for (const group of ['', point === '.' ? ',' : '.', '\u00a0', '\u202f', "'"]) {
        const numbers: [string, (v: number) => string][] = [
          ['whole', (v) => write(String(v), point, group)],
          ['decimals', (v) => write(v.toFixed(1), point, group)],
          ...(group ? [] : [['E', (v: number) => v.toExponential(6).toUpperCase().replace('.', point)] as [string, (v: number) => string]]),
        ];
        for (const [name, of] of numbers) {
          for (const sep of ['\t', ';', ' ', '  ', ' | ', ', ', ',']) {
            // these cannot be told apart
            if (sep === ',' && (point === ',' || group === ',')) continue;
            const what = JSON.stringify([point, group, name, sep]);
            const m = mz.map((x) => x.toFixed(4).replace('.', point));
            const v = int.map(of);
            const rows = (...cells: ((i: number) => string | number)[]) => m.map((_, i) => cells.map((c) => c(i)).join(sep));
            check(rows((i) => m[i], (i) => v[i]), what);
            check(rows((i) => m[i], (i) => v[i], () => 'C4H9+'), `${what} with a note`);
            // with a comma as separator, a header is a CSV file, and numbers with commas would be in quotes
            if (sep === ', ' && (point === ',' || group === ',')) continue;
            const head = (...names: string[]) => names.join(sep);
            check([head('m/z', 'Intensity'), ...rows((i) => m[i], (i) => v[i])], `${what} with a header`);
            check([head('#', 'm/z', 'z', 'Rel. Int.', 'S/N'), ...rows((i) => i + 1, (i) => m[i], () => 1, (i) => v[i], () => 9)], `${what} as a table`);
          }
        }
      }
    }
    expect(tried).toBeGreaterThan(400);
  });

  it('tables copied from other programs: the header tells the columns', () => {
    for (const s of [
      '#\tm/z\tRes.\tS/N\tI\n1\t57.0700\t9000\t5.1\t12\n2\t97.1000\t9100\t30.2\t80', // Bruker
      'm/z\tz\tAbund\n57.07\t\t12\n97.1\t1\t80', // Agilent
      'Intensity,m/z\n12,57.07\n80,97.1',
      'Mass;Intensity\n57,07;12\n97,1;80',
      'PK$PEAK: m/z int. rel.int.\n  57.07 12 150\n  97.1 80 999', // MassBank
      'mz\tintensity\n1\t57.07\t12\n2\t97.1\t80', // R: row names without a header
      '"","mz","intensity"\n"1",57.07,12\n"2",97.1,80',
      '# mz intensity noise\n57.07 12 1\n97.1 80 1', // numpy
      '#Point,X(Thompsons),Y(Counts)\n0,57.07,12\n1,97.1,80', // Agilent
      'm/z\tResolution\tIntensity (cps)\n57.07\t9000\t12\n97.1\t9100\t80',
      'm/z,Charge,Relative Abundance\n57.07,1,12\n97.1,1,80',
      'm/z  z  Rel. Int. (%)\n57.07  1  12\n97.1  1  80',
      'm/z\tz\tSignal\n57.07\t1\t12\n97.1\t1\t80',
      'MS/MS of m/z 647.4590\nm/z\tz\tAbund\n57.07\t1\t12\n97.1\t1\t80',
      'MS/MS of m/z 647.4590\n57.07 12\n97.1 80',
      'Fragment m/z [Da]\tcounts\n57.07\t12\n97.1\t80',
      ...['Meas. m/z', 'm/z meas.', '#m/z', 'Exact m/z', 'Accurate Mass', 'Masse'].map((n) => `${n}\tz\tIntensity\n57.07\t1\t12\n97.1\t1\t80`),
      'Mass/Charge, Da\tWidth, Da\tArea\tHeight, cps\n57.07\t0.01\t3\t12\n97.1\t0.01\t20\t80', // SCIEX
      'm/z z Abund\n--- - -----\n57.07 1 12\n97.1 1 80',
      // a title above the header
      'Mass list\n#\tm/z\tRes.\tS/N\tI\n1\t57.07\t9000\t5.1\t12\n2\t97.1\t9100\t30.2\t80',
      'Mass Spectrum\nIntensity\tm/z\n12\t57.07\n80\t97.1',
      'Peak mass\n57.07 12\n97.1 80',
      'Sorted by intensity\n57.07 12 x\n97.1 80 y',
      // the last column has no name
      'm/z\tIntensity\n57.07\t12\t10\n97.1\t80\t100',
      'No., mz, intensity\n1, 57.07, 12, C4H9+\n2, 97.1, 80, C7H13+',
      'Mass (Da)\n57.07\t12\n97.1\t80',
      'mz\n57.07 12\n97.1 80',
    ]) {
      const p = readPeakList(s);
      expect([[...p.mz], [...p.int]], s).toEqual([[57.07, 97.1], [12, 80]]);
    }
    // the same table without its header: not guessed
    expect(readPeakList('1\t57.07\t9000\t12\n2\t97.1\t9100\t80\n3\t99.1\t9100\t80').mz.length).toBe(0);
    for (const s of ['0,57.07,12\n1,97.1,80\n2,99.1,80', '1, 57.07, 12\n2, 97.1, 80\n3, 99.1, 5', '1. 57.07 12\n2. 97.1 80\n3. 99.1 5', '1.\t57,07\t12\n2.\t97,1\t80\n3.\t99,1\t5']) {
      expect(readPeakList(s).mz.length, s).toBe(0);
    }
    // nor a header that does not tell where the m/z or the intensities are, nor rows with empty cells
    for (const s of ['m/z\tz\tX\n57.07\t1\t12\n97.1\t1\t80', 'Ion\tz\tIntensity\n57.07\t1\t12\n97.1\t1\t80', 'm/z z Abund\n57.07 1 12\n97.1 80', 'm/z z Abund\n57.07 12\n97.1 1 80']) {
      expect(readPeakList(s).mz.length, s).toBe(0);
    }
  });

  it('long input: many empty rows, and very many peaks on one line', () => {
    const start = performance.now();
    expect(detectSpectrumFormat(`57.07 12\n${'\t\t\t\n'.repeat(60_000)}`)).toBe('peaks');
    expect(performance.now() - start).toBeLessThan(500);
    expect(readPeakList('57.0702:12 '.repeat(90_000)).mz.length).toBe(90_000);
  });

  it('several peaks on one line, and lines without an intensity', () => {
    for (const s of ['57.0702, 12; 97.1, 80; 99.1, 5', '57.0702 12, 97.1 80, 99.1 5', '57.0702:12, 97.1:80, 99.1:5', '57.0702:12,97.1:80,99.1:5', '57,0702 12,0; 97,1 80; 99,1 5', '57.0702 12 | 97.1 80 | 99.1 5 |', '57.0702:12,\n97.1:80,\n99.1:5', '57,0702:12 97,1:80 99,1:5']) {
      const p = readPeakList(s);
      expect([[...p.mz], [...p.int]], s).toEqual([[57.0702, 97.1, 99.1], [12, 80, 5]]);
    }
    // a lipid name behind the peak
    const named = readPeakList('281.2486,1234,18:1');
    expect([[...named.mz], [...named.int]]).toEqual([[281.2486], [1234]]);
    for (const s of ['57,0702\tn/a\n97.1 80', '57,0702\n97.1 80', '57.0702 0\n97.1 80', '57,0702 0\n97.1 80']) expect([...readPeakList(s).mz], s).toEqual([97.1]);
  });

  it('tells peak lists from feature tables by the name of the intensities', () => {
    for (const s of ['m/z,Intensity', 'm/z,Relative Abundance,Annotation', 'Index,m/z,Intensity (%)', '#,m/z,Rel. Int.', 'm/z,rel_int', 'm/z,Area,Annotation', 'm/z,Absolute Intensity [counts]']) {
      expect(intensityColumn(s.split(',')), s).toBeGreaterThan(0);
    }
    for (const s of ['ID,m/z,Name', 'ID,m/z,QC1 intensity,QC2 intensity', 'ID,m/z,Area S1,Area S2', 'ID,m/z,Intensity (QC1),Intensity (QC2)', 'ID,m/z,S1,S2']) {
      expect(intensityColumn(s.split(',')), s).toBe(-1);
    }
  });

  it('polarity and title only as far as the file states them', () => {
    const one = (...lines: string[]) => readMgf(['BEGIN IONS', 'PEPMASS=283.26', ...lines, '57.07 12', 'END IONS'].join('\n')).spectra[0];
    const pol = ['CHARGE=1', 'CHARGE=0+', 'CHARGE=1+', 'CHARGE=+1', 'CHARGE=2+', 'CHARGE=-1', 'CHARGE=1-', 'ION=[M+H]+', 'ADDUCT=[M+2H]2+', 'ADDUCT=[M-H]-', 'IONMODE=negative'];
    expect(pol.map((l) => one(l).pol)).toEqual([null, null, 0, 0, 0, 1, 1, 0, 0, 1, 1]);
    expect([one('TITLE=a'), one('FEATURE_ID=7'), one('SCANS=12'), one()].map((s) => s.title)).toEqual(['a', 'Feature 7', 'Scan 12', 'Spectrum 1']);
  });

  it('MGF: RT in seconds, MS1 scans skipped, polarity from charge', () => {
    const { spectra, skipped } = readMgf(
      'BEGIN IONS\nTITLE=a\nPEPMASS=283.26 1000\nCHARGE=1-\nRTINSECONDS=90\nFEATURE_ID=7\n57.07 12\n97.1 80\nEND IONS\nBEGIN IONS\nMSLEVEL=1\nPEPMASS=1\n5 5\nEND IONS',
    );
    expect(skipped).toBe(1);
    expect(spectra[0]).toMatchObject({ title: 'a', mz: 283.26, pol: 1, rt: 1.5, key: '7' });
  });

  it('MGF and MSP with other field names, or written on a computer with decimal commas', () => {
    const mgf = (...l: string[]) => readMgf(['BEGIN IONS', ...l, '57,07 12,5', '97,1 80', 'END IONS'].join('\n'));
    expect(mgf('COMPOUND_NAME=a', 'PRECURSOR_MZ=283.2654', 'MS_LEVEL=2', 'IONMODE=positive').spectra).toMatchObject([{ title: 'a', mz: 283.2654, pol: 0, rt: null }]);
    expect(mgf('PEPMASS=283,2654 1000', 'RTINSECONDS=90,6').spectra).toMatchObject([{ mz: 283.2654, rt: 1.51 }]);
    expect(mgf('PEPMASS=283.2654', 'MS_LEVEL=1').skipped).toBe(1);
    const msp = readMsp('NAME: a\nPRECURSORMZ: 283,2654\nRETENTIONTIME: 4,25\nNum Peaks: 2\n57,07\t12,5\n97,1\t80\n\nNAME: b\nPRECURSORMZ: 283.2\nRETENTIONTIME: 90 sec\nNum Peaks: 1\n57.07 12\n');
    expect(msp.spectra).toMatchObject([{ mz: 283.2654, rt: 4.25 }, { rt: 1.5 }]);
    for (const s of [mgf('PEPMASS=1').spectra[0], msp.spectra[0]]) expect([[...s.peaks.mz], [...s.peaks.int]]).toEqual([[57.07, 97.1], [12.5, 80]]);
  });

  it('MSP: MassBank/NIST style without blank lines and with annotations', () => {
    const { spectra } = readMsp(
      'Name: a\nPrecursorMZ: 283.26\nIon_mode: P\nNum Peaks: 2\n57.07 12 "C4H9+"\n97.1 80\nName: b\nPRECURSORMZ: 300\nPrecursor_type: [M-H]-\nRETENTIONTIME: 4.2\nNum Peaks: 1\n50 5\n',
    );
    expect(spectra.map((s) => [s.title, s.mz, s.pol, s.rt, s.peaks.mz.length])).toEqual([
      ['a', 283.26, 0, null, 2],
      ['b', 300, 1, 4.2, 1],
    ]);
  });

  it('reads the released libraries completely', () => {
    const dir = path.join(ROOT, 'ref_db/libraries');
    const { library_exports } = JSON.parse(fs.readFileSync(path.join(ROOT, `ref_db/build_summary_${db.version}.json`), 'utf8'));
    for (const file of ['Pos_Core_AHigh', 'Neg_Core_AHigh', 'Pos_Extended', 'Neg_Extended', 'Level1_Authentic_Standards']) {
      const n = library_exports[file];
      const a = readMsp(fs.readFileSync(path.join(dir, `LipidCAT_${db.version}_${file}.msp`), 'utf8'));
      const b = readMgf(fs.readFileSync(path.join(dir, `LipidCAT_${db.version}_${file}.mgf`), 'utf8'));
      expect([file, a.spectra.length, a.skipped, b.spectra.length, b.skipped]).toEqual([file, n, 0, n, 0]);
    }
  });

  it('exported spectra read back identically', () => {
    for (let i = 0; i < db.spec.id.length; i += 97) {
      const p = peaksOf(db, 'db', i);
      const f = db.spec.feat[i];
      for (const [fmt, read] of [['msp', readMsp], ['mgf', readMgf]] as const) {
        const { spectra } = read(writeSpectrum(db, i, fmt));
        expect(spectra.length).toBe(1);
        const s = spectra[0];
        expect([s.mz, s.pol]).toEqual([db.feat.mz[f], db.feat.pol[f]]);
        expect(s.rt!).toBeCloseTo(db.spec.rt[i], 2);
        expect([...s.peaks.mz]).toEqual([...p.mz]);
        expect([...s.peaks.int]).toEqual([...p.int]);
      }
    }
  });
});

const opts: ScreenOptions = {
  columns: { mz: 1, rt: 2, ms2: 4, name: 3, adduct: -1, id: 0 },
  rtUnit: 'min', pol: 0, ppm: 10, rtMode: 'same', rtTol: 0.3, anchors: [], containers: 0, strict: false,
};

describe('screening rules', () => {
  const { feat, spec } = db;
  const primary = (test: (f: number) => boolean) =>
    feat.id.findIndex((_, f) => {
      if (feat.pol[f] !== 0 || feat.grade[f] === 3 || !test(f)) return false;
      // alone in its window, so the expected verdict is clear
      return feat.id.every((__, g) => g === f || feat.pol[g] !== 0 || Math.abs(feat.mz[g] - feat.mz[f]) / feat.mz[f] > 25e-6);
    });
  const exo = primary((f) => feat.action[f] === ACTION.exogenous && spec.core[db.specStart[f]] === 1);
  const lipid = primary((f) => feat.action[f] === ACTION.lipid);
  const ms1 = feat.id.findIndex((_, f) => feat.pol[f] === 0 && feat.grade[f] === 3 && feat.id.every((__, g) => g === f || feat.pol[g] !== 0 || Math.abs(feat.mz[g] - feat.mz[f]) / feat.mz[f] > 25e-6));
  const ms2 = (f: number) => {
    const p = peaksOf(db, 'db', db.specStart[f]);
    return Array.from(p.mz, (m, k) => `${m}:${p.int[k]}`).join(' ');
  };
  const run = async (rows: string[], o: Partial<ScreenOptions> = {}) => {
    const t = parseTable(['id\tm/z\trt\tname\tMS/MS spectrum', ...rows].join('\n'));
    const op = { ...opts, ...o };
    const r = await screen(lib, readColumns(t, op), op);
    return { t, r, v: Array.from(r.verdict, (x) => VERDICTS[x]), why: Array.from(r.reason) };
  };
  const row = (id: string, mz: number, rt: number | string, name = '', peaks = '') => `${id}\t${mz}\t${rt}\t${name}\t${peaks}`;

  it('gives the documented verdicts', async () => {
    expect([exo, lipid, ms1].every((x) => x >= 0)).toBe(true);
    const x = [feat.mz[exo], feat.rt[exo]] as const;
    const bad = '90.1:100 111.2:60 133.3:80';
    const cases: [string, string, number][] = [
      [row('mz+rt', ...x), 'remove', REASON.mzRt],
      [row('msms', ...x, '', ms2(exo)), 'remove', REASON.msms],
      [row('named', ...x, 'PC 34:1'), 'review', REASON.named],
      [row('disagree', ...x, '', bad), 'review', REASON.msmsDisagrees],
      [row('rt off', x[0], x[1] + 3, '', ms2(exo)), 'review', REASON.rtDiffers],
      [row('rt off, no msms', x[0], x[1] + 3), 'keep', REASON.none],
      [row('no rt', x[0], ''), 'review', REASON.mzOnly],
      [row('lipid', feat.mz[lipid], feat.rt[lipid]), 'flag', REASON.lipid],
      [row('lipid named', feat.mz[lipid], feat.rt[lipid], 'FA 18:0'), 'flag', REASON.lipid],
      [row('ms1 only', feat.mz[ms1], feat.rt[ms1]), 'review', REASON.noEntryMsms],
      [row('nothing', 1234.5678, 5), 'keep', REASON.none],
      [row('no m/z', NaN, 5), 'keep', REASON.noMz],
    ];
    const { v, why, r } = await run(cases.map((c) => c[0]));
    expect(v.map((x, i) => [r.label[i], x, why[i]])).toEqual(cases.map((c, i) => [r.label[i], c[1], c[2]]));
  });

  it('a natural lipid is never removed, also at another RT or from another container', async () => {
    const near = feat.id
      .map((_, f) => f)
      .filter((f) => feat.pol[f] === 0 && feat.action[f] !== ACTION.lipid && db.specStart[f] < db.specStart[f + 1])
      .filter((f) => feat.id.some((_, g) => feat.action[g] === ACTION.lipid && feat.pol[g] === 0 && Math.abs(feat.mz[g] - feat.mz[f]) / feat.mz[f] < 5e-6));
    const { v } = await run(near.map((f) => row(feat.id[f], feat.mz[f], feat.rt[f], '', ms2(f))));
    // the spectrum search must give the same answer
    const flagged = near.filter((f) => {
      const q = { title: '', mz: feat.mz[f], rt: null, pol: 0 as const, peaks: peaksOf(db, 'db', db.specStart[f]) };
      return searchOne(lib, q, { pol: 0, ppm: 5, rtTol: null, minMz: 85, tol: 0.02, scope: 'extended' }).verdict === 'flag';
    });
    expect(flagged.length).toBeGreaterThan(20);
    expect(flagged.filter((f) => v[near.indexOf(f)] === 'remove').map((f) => feat.id[f])).toEqual([]);

    // whatever container is chosen, the spectra and positions of all look-alikes stay in the table
    const lipids = feat.id.map((_, f) => f).filter((f) => feat.action[f] === ACTION.lipid && feat.pol[f] === 0 && db.specStart[f] < db.specStart[f + 1]);
    const rows = lipids.flatMap((f) => [row('a', feat.mz[f], feat.rt[f]), row('b', feat.mz[f], feat.rt[f], '', ms2(f))]);
    for (const containers of [0, 1, 2, 4, 8]) expect((await run(rows, { containers })).v.filter((x) => x === 'remove').length, `containers ${containers}`).toBe(0);
  });

  it('entries whose spectra have nothing to compare do not count as proof', async () => {
    const blind = primary((f) => {
      const own = lib.spectraOf(f);
      return feat.action[f] !== ACTION.lipid && db.specStart[f] < db.specStart[f + 1] && own.every((e) => !lib.vector(e, 85));
    });
    if (blind < 0) return;
    const { v, why } = await run([row('a', feat.mz[blind], feat.rt[blind], '', '90.1:100 111.2:60'), row('b', feat.mz[blind], feat.rt[blind])]);
    expect([v, why]).toEqual([['review', 'remove'], [REASON.noEntryMsms, REASON.mzRt]]);
  });

  it('the chance estimate does not count the match itself, also with a wide RT window', async () => {
    const { r } = await run([row('a', feat.mz[exo], feat.rt[exo])], { rtTol: 3 });
    expect([r.unproven, r.chance]).toEqual([1, 0]);
  });

  it('every row of a blank is a real match, not chance', async () => {
    const own = feat.id.map((_, f) => f).filter((f) => feat.pol[f] === 0 && feat.grade[f] < 3);
    const { r } = await run(own.map((f) => row(feat.id[f], feat.mz[f], feat.rt[f])));
    expect(r.unproven).toBe(own.length);
    expect(r.chance).toBe(0);
  });

  it('ions of the other polarity are left out if a table has both', async () => {
    const at = `${feat.mz[exo]}\t${feat.rt[exo]}`;
    const table = (...adducts: string[]) => parseTable(['id\tm/z\trt\tadduct', ...adducts.map((a, i) => `${i}\t${at}\t${a}`)].join('\n'));
    const go = async (t: ReturnType<typeof parseTable>, pol: 0 | 1) => {
      const o = { ...opts, columns: t.guess, pol };
      return screen(lib, readColumns(t, o), o);
    };
    const both = table('[M+H]+', '[M-H]-', '');
    const r = await go(both, 0);
    expect([Array.from(r.verdict, (x) => VERDICTS[x]), Array.from(r.reason), r.otherPol]).toEqual([
      ['remove', 'keep', 'remove'], [REASON.mzRt, REASON.otherPol, REASON.mzRt], 1,
    ]);
    expect(exportTable(lib, both, r, false).split('\r\n')[2]).toContain('other_polarity');
    expect((await go(both, 1)).otherPol).toBe(1);
    // one polarity only: the user's choice counts, whatever the adducts say
    expect([(await go(table('[M+H]+', '[M+H]+'), 1)).otherPol, (await go(table('[M-H]-', '[M-H]-'), 0)).otherPol]).toEqual([0, 0]);
  });

  it('the evidence of a match at another RT names both parts', async () => {
    const { r, t } = await run([row('a', feat.mz[exo], feat.rt[exo] + 3, '', ms2(exo)), row('b', feat.mz[exo], feat.rt[exo], '', ms2(exo)), row('c', feat.mz[exo], feat.rt[exo]), row('d', 1234.5, 5)]);
    expect([0, 1, 2, 3].map((i) => evidenceText(r, i))).toEqual(['m/z + MS/MS', 'MS/MS', 'm/z + RT', '']);
    expect(exportTable(lib, t, r, false).split('\r\n')[1]).toContain('review\tm/z + MS/MS\trt_differs');
  });

  it('a table with decimal commas gives the same result as one with points', async () => {
    const cells = (f: number, k: number) => [String(k), feat.mz[f].toFixed(4), feat.rt[f].toFixed(2), 'Unknown', ms2(f).replace(/:([\d.]+)/g, (_, v) => `:${Math.round(Number(v) * 100)}`)];
    const some = feat.id.map((_, f) => f).filter((f) => feat.pol[f] === 0 && feat.grade[f] < 3 && f % 20 === 0);
    const text = (sep: string, point: string) => [['ID', 'm/z', 'RT (min)', 'Name', 'MS/MS spectrum'], ...some.map(cells)].map((r) => r.join(sep).replaceAll('.', point)).join('\n');
    const results = [];
    for (const [sep, point] of [['\t', '.'], ['\t', ','], [';', ',']]) {
      const t = parseTable(text(sep, point));
      const o = { ...opts, columns: t.guess };
      const r = await screen(lib, readColumns(t, o), o);
      results.push([r.withMs2, Array.from(r.verdict), Array.from(r.reason)]);
    }
    expect(results[0][0]).toBeGreaterThan(some.length / 2);
    expect(results[1]).toEqual(results[0]);
    expect(results[2]).toEqual(results[0]);
  });

  it('never removes on m/z alone, and strict mode needs MS/MS', async () => {
    const rows = [row('a', feat.mz[exo], feat.rt[exo]), row('b', feat.mz[exo], feat.rt[exo], '', ms2(exo))];
    expect((await run(rows, { rtMode: 'ignore' })).v).toEqual(['review', 'remove']);
    expect((await run(rows, { strict: true })).v).toEqual(['review', 'remove']);
  });

  it('MS/MS from an MGF: same ID and same m/z, best spectrum counts', async () => {
    const t = parseTable(['id\tm/z\trt', `1\t${feat.mz[exo]}\t${feat.rt[exo]}`, `2\t${feat.mz[exo]}\t${feat.rt[exo]}`].join('\n'));
    const good = `BEGIN IONS\nFEATURE_ID=1\nPEPMASS=${feat.mz[exo] + 0.002}\n${ms2(exo).split(' ').map((p) => p.replace(':', ' ')).join('\n')}\nEND IONS\n`;
    const poor = `BEGIN IONS\nFEATURE_ID=1\nPEPMASS=${feat.mz[exo]}\n90.1 100\n111.2 60\nEND IONS\n`;
    const other = `BEGIN IONS\nFEATURE_ID=2\nPEPMASS=${feat.mz[exo] + 40}\n90.1 100\nEND IONS\n`;
    const byRow = spectraByRow(readMgf(good + poor + other).spectra);
    const o = { ...opts, columns: { ...opts.columns, name: -1, ms2: -1 } };
    const cols = readColumns(t, o, byRow);
    expect(cols.ms2.map((x) => x.length)).toEqual([2, 0]);
    const r = await screen(lib, cols, o);
    expect([r.withMs2, Array.from(r.evidence)]).toEqual([1, [EVIDENCE.msms, EVIDENCE.mzRt]]);
  });

  it('container filter hides entries of other containers', async () => {
    const only = [1, 2, 4, 8].find((m) => !(feat.cont[exo] & m));
    if (only) expect((await run([row('a', feat.mz[exo], feat.rt[exo])], { containers: only })).v).toEqual(['keep']);
  });

  it('finds spiked standards at the right RT', () => {
    const f = localFile('serum_pos.csv');
    if (!f) return;
    const { calibration } = JSON.parse(fs.readFileSync(localFile('serum_reference.json')!, 'utf8'));
    const obs: number[] = calibration
      .filter((c: { anchor_type: string }) => c.anchor_type === 'SPLASH_deuterated_standard')
      .map((c: { obs_rt_colcarlos_min: number }) => c.obs_rt_colcarlos_min);
    const std = db.rtAnchors.map((a, i) => ({ a, i })).filter((x) => x.a.default && x.a.pol === 0);
    expect(obs.length).toBe(std.length);
    const t = parseTable(fs.readFileSync(f, 'utf8'));
    const c = readColumns(t, { columns: t.guess, rtUnit: 'min' });
    const mz = Float64Array.from([...c.mz, ...std.map((s, k) => s.a.mz * (1 + (k % 2 ? 3e-6 : -3e-6)))]);
    const rt = Float64Array.from([...c.rt, ...obs]);
    const found = new Map(findAnchors(db, 0, mz, rt, 10).map((p) => [p.anchor, p.rt]));
    std.forEach((s, k) => expect(found.get(s.i), s.a.name).toBe(obs[k]));
    // without them nothing is invented
    expect(findAnchors(db, 0, c.mz, c.rt, 10)).toEqual([]);
  });

  it('export keeps the original table and adds aligned columns', async () => {
    const parsed = parseTable(MSDIAL);
    const o = { ...opts, columns: parsed.guess };
    const r = await screen(lib, readColumns(parsed, o), o);
    const lines = exportTable(lib, parsed, r, false).trimEnd().split('\r\n');
    MSDIAL.split('\n').forEach((l, i) => expect(lines[i].startsWith(l)).toBe(true));
    const widths = lines.slice(4).map((l) => l.split('\t').length);
    expect(new Set(widths).size).toBe(1);
    expect(lines[4]).toContain('LipidCAT_verdict\tLipidCAT_evidence');

    const { t, r: r2 } = await run([row('gone', feat.mz[exo], feat.rt[exo]), row('stays', 1234.5, 5)]);
    expect(r2.evidence[0]).toBe(EVIDENCE.mzRt);
    const kept = exportTable(lib, t, r2, true);
    expect(kept).toContain('stays');
    expect(kept).not.toContain('gone');
  });

  it('export writes numbers and row names the way the table does', async () => {
    const at = (f: number, d: string) => [feat.mz[f].toFixed(4), feat.rt[f].toFixed(2)].map((x) => x.replace('.', d)).join(';');
    const comma = parseTable(`ID;m/z;RT (min)\n1;${at(exo, ',')}\n2;${at(lipid, ',')}\n`);
    const o = { ...opts, columns: comma.guess };
    const [head, first] = exportTable(lib, comma, await screen(lib, readColumns(comma, o), o), false).split('\r\n').map((l) => l.split(';'));
    expect(first[head.indexOf('LipidCAT_ppm')]).toMatch(/^-?\d+,\d+$/);

    const named = parseTable(`mz\trt\n1\t${feat.mz[exo]}\t${feat.rt[exo]}\n2\t700.5\t3\n`);
    const p = { ...opts, columns: named.guess };
    const lines = exportTable(lib, named, await screen(lib, readColumns(named, p), p), false).trimEnd().split('\r\n').map((l) => l.split('\t'));
    expect(lines.map((l) => l.length)).toEqual([18, 18, 18]);
    expect(lines.map((l) => l[3])).toEqual(['LipidCAT_verdict', 'remove', 'keep']);
  });
});
