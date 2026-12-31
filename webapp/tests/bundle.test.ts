import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { RELEASES } from '../src/content/releases';
import { decodeBundle, explanationOf, FRAGMENT_MECHANISMS, peaksOf } from '../src/engine/bundle';
import { loadLibrary, readCsv, ROOT } from './helpers';

const lib = loadLibrary();
const { db } = lib;
const table = (t: string) => readCsv(path.join(ROOT, 'ref_db/tables', `${t}.csv`));

describe('data bundle equals the DB tables', () => {
  it('has the released counts', () => {
    expect(db.comp.id.length).toBe(db.counts.compounds);
    expect(db.feat.id.length).toBe(db.counts.features);
    expect(db.spec.id.length).toBe(db.counts.spectra);
    expect(db.std.id.length).toBe(db.counts.level1_authentic_standards);
    expect(db.evid.feat.length).toBe(db.counts.feature_container_evidence);
    expect(db.feat.grade.filter((g) => g < 3).length).toBe(db.counts.primary_ms2_features);
    // the release list on the Downloads page starts with this version
    expect(RELEASES[0].version).toBe(db.version);
  });

  it('names no internal files', () => {
    const internal = /\w\.(d|raw|csv|xlsx|py|json)\b|(raw|processed)_data/;
    expect(internal.test('Pos_Std-1_MS1_Full_Rep01_20250101.d')).toBe(true); // the search itself works
    const texts = [db.strings, db.vocab.sources, db.vocab.coverage, db.vocab.blankTiers].flat();
    expect(texts.filter((t) => internal.test(t))).toEqual([]);
    expect(db.vocab.sources.some((t) => /^Level2b_StdMS1RT_PDMS_STD_RUN_\d+$/.test(t))).toBe(true);
  });

  it('features: every value matches features.csv', () => {
    const rows = table('features');
    expect(rows.length).toBe(db.feat.id.length);
    const ix = new Map(db.feat.id.map((id, i) => [id, i]));
    const { feat, comp, vocab } = db;
    const mask = (m: number, v: string[]) => v.filter((_, k) => m & (1 << k)).sort().join(';');
    const same = (a: number, b: string) => (b === '' ? Number.isNaN(a) : Math.abs(a - Number(b)) < 5e-6);
    let bad = 0;
    for (const r of rows) {
      const i = ix.get(r.feature_id)!;
      const ok =
        comp.id[feat.comp[i]] === r.compound_id &&
        feat.mz[i] === Number(r.canonical_mz) &&
        same(feat.rt[i], r.canonical_rt_dionex_min) &&
        same(feat.rtB[i], r.rt_bruker_min) &&
        same(feat.rtQ[i], r.rt_qehf_min) &&
        same(feat.rtA[i], r.rt_agilent_min) &&
        same(feat.rtE[i], r.rt_exploris_min) &&
        vocab.adducts[feat.adduct[i]] === r.adduct &&
        vocab.actions[feat.action[i]] === r.recommended_action &&
        vocab.levels[feat.level[i]] === r.schymanski_level &&
        vocab.grades[feat.grade[i]] === r.quality_grade &&
        (feat.pol[i] === 0 ? 'Pos' : 'Neg') === r.polarity &&
        mask(feat.cont[i], vocab.containers) === r.containers_list.split(';').sort().join(';') &&
        mask(feat.plat[i], vocab.instruments) === r.platforms_list.split(';').sort().join(';');
      if (!ok) bad++;
    }
    expect(bad).toBe(0);
  });

  it('ion-level Schymanski guard: no Grade D (MS1-only) feature is Level_1 or Level_2a', () => {
    const { feat, vocab } = db;
    const gradeD = vocab.grades.indexOf('D');
    const l1 = vocab.levels.indexOf('Level_1');
    const l2a = vocab.levels.indexOf('Level_2a');
    let bad = 0;
    for (let i = 0; i < feat.id.length; i++) {
      if (feat.grade[i] === gradeD && (feat.level[i] === l1 || feat.level[i] === l2a)) bad++;
    }
    expect(bad).toBe(0);
  });

  it('case-study curation fixes: PDMS/ethoxylate labels and 1-deoxyceramide mimic protection', () => {
    const { feat, comp, vocab, strings } = db;
    const check = (fid: string, formula: string, category: string, action: string) => {
      const i = feat.id.indexOf(fid);
      expect(i, fid).toBeGreaterThanOrEqual(0);
      const c = feat.comp[i];
      expect(strings[comp.formula[c]], fid).toBe(formula);
      expect(vocab.categories[comp.cat[c]].label, fid).toBe(category);
      expect(vocab.actions[feat.action[i]], fid).toBe(action);
    };
    check('LCAT_MC_POS_1077', 'C9H26O5Si5', 'Siloxane (PDMS)', 'EXCLUDE_UNANNOTATED_LEACHABLE');
    check('LCAT_E_POS_0084', 'C40H82O12', 'Polyether / surfactant', 'EXCLUDE_UNANNOTATED_LEACHABLE');
    check('LCAT_MC_POS_0788', 'C34H69NO2', 'Fatty amide / slip agent', 'WARN_QUANT_INTERFERENCE');
  });

  it('compounds: names, formulas and structures match compounds.csv', () => {
    const rows = table('compounds');
    const ix = new Map(db.comp.id.map((id, i) => [id, i]));
    let bad = 0;
    for (const r of rows) {
      const i = ix.get(r.compound_id)!;
      const s = db.comp.structure[i];
      const ok =
        db.strings[db.comp.name[i]] === r.structural_name.trim() &&
        db.strings[db.comp.formula[i]] === r.formula.trim() &&
        (s < 0 ? '' : db.structures.smiles[s]) === r.smiles.trim() &&
        db.vocab.classes[db.comp.cls[i]] === r.chemical_class.trim();
      if (!ok) bad++;
    }
    expect(bad).toBe(0);
  });

  it('spectra: every peak matches spectra.csv', () => {
    const rows = table('spectra');
    const ix = new Map(db.spec.id.map((id, i) => [id, i]));
    let bad = 0;
    for (const r of rows) {
      const i = ix.get(r.spectrum_id)!;
      const p = peaksOf(db, 'db', i);
      const want = JSON.parse(r.peaks_json) as [number, number][];
      const ok =
        db.feat.id[db.spec.feat[i]] === r.feature_id &&
        db.spec.obs[i] === Number(r.obs_prec_mz) &&
        db.vocab.tiers[db.spec.tier[i]] === r.quality_tier &&
        db.vocab.instruments[db.spec.inst[i]] === r.instrument &&
        want.length === p.mz.length &&
        want.every(([m, v], k) => m === p.mz[k] && v === p.int[k]);
      if (!ok) bad++;
    }
    expect(bad).toBe(0);
  });

  it('standards: every peak matches level1_authentic_standards.csv', () => {
    const rows = table('level1_authentic_standards');
    const ix = new Map(db.std.id.map((id, i) => [id, i]));
    let bad = 0;
    for (const r of rows) {
      const i = ix.get(r.std_spectrum_id)!;
      const p = peaksOf(db, 'std', i);
      const want = JSON.parse(r.peaks_json) as [number, number][];
      if (!(want.length === p.mz.length && want.every(([m, v], k) => m === p.mz[k] && v === p.int[k]))) bad++;
    }
    expect(rows.length).toBe(db.std.id.length);
    expect(bad).toBe(0);
  });

  it('row offsets are consistent', () => {
    for (let f = 0; f < db.feat.id.length; f++) {
      for (let i = db.specStart[f]; i < db.specStart[f + 1]; i++) if (db.spec.feat[i] !== f) throw new Error('spec');
      for (let i = db.evidStart[f]; i < db.evidStart[f + 1]; i++) if (db.evid.feat[i] !== f) throw new Error('evid');
    }
    for (let c = 0; c < db.comp.id.length; c++)
      for (let k = db.compStart[c]; k < db.compStart[c + 1]; k++)
        if (db.feat.comp[db.compFeat[k]] !== c) throw new Error('comp');
  });

  it('structures carry valid 2D atom coordinates and bond index pairs', () => {
    const { smiles, size, atoms, bonds } = db.structures;
    const [w, h] = size;
    expect(atoms.length).toBe(smiles.length);
    expect(bonds.length).toBe(smiles.length);
    for (let i = 0; i < smiles.length; i++) {
      const a = atoms[i];
      const b = bonds[i];
      expect(a).toBeInstanceOf(Float32Array);
      expect(b).toBeInstanceOf(Uint16Array);
      expect(a.length).toBeGreaterThan(0);
      expect(a.length % 2).toBe(0);
      expect(b.length % 2).toBe(0);
      const nAtoms = a.length / 2;
      for (let k = 0; k < a.length; k += 2) {
        expect(Number.isFinite(a[k])).toBe(true);
        expect(Number.isFinite(a[k + 1])).toBe(true);
        expect(a[k]).toBeGreaterThanOrEqual(0);
        expect(a[k]).toBeLessThanOrEqual(w);
        expect(a[k + 1]).toBeGreaterThanOrEqual(0);
        expect(a[k + 1]).toBeLessThanOrEqual(h);
      }
      for (let k = 0; k < b.length; k++) {
        expect(b[k]).toBeLessThan(nAtoms);
      }
    }
  });

  it('fragment explanations: Tier 1 (Irgafos 168, DBP) and Tier 2 (Irgaclear XT 386)', () => {
    const featIdx = (id: string) => {
      const idx = db.feat.id.indexOf(id);
      expect(idx).toBeGreaterThanOrEqual(0);
      return idx;
    };
    const repSpecOf = (fid: string) => {
      const f = featIdx(fid);
      for (let s = db.specStart[f]; s < db.specStart[f + 1]; s++) {
        if (db.spec.rep[s]) return s;
      }
      return db.specStart[f];
    };

    // Dibutyl phthalate (Tier 1): m/z 149.02 structurally matched (C8H5O3+)
    const dbpSpec = repSpecOf('LCAT_E_POS_0250');
    const dbpExp = explanationOf(db, 'db', dbpSpec);
    expect(dbpExp).not.toBeNull();
    expect(dbpExp!.tier).toBe(1);
    expect(dbpExp!.totalAtoms).toBe(20);
    const dbpPeaks = peaksOf(db, 'db', dbpSpec);
    const dbp149 = dbpExp!.items.find((it) => Math.abs(dbpPeaks.mz[it.peak] - 149.023) < 0.01);
    expect(dbp149).toBeDefined();
    expect(dbp149!.kind).toBe('structure');
    expect(dbp149!.formula).toBe('C8H5O3');
    expect(dbp149!.atoms.length).toBeGreaterThan(0);
    expect(dbpExp!.byPeak.get(dbp149!.peak)).toBe(dbp149);

    // Irgafos 168 (Tier 1): m/z 57.07 (C4H9+) & 441.29 (C28H42O2P+) structurally matched
    const irgSpec = repSpecOf('LCAT_E_POS_0001');
    const irgExp = explanationOf(db, 'db', irgSpec);
    expect(irgExp).not.toBeNull();
    expect(irgExp!.tier).toBe(1);
    expect(irgExp!.totalAtoms).toBe(46);
    const irgPeaks = peaksOf(db, 'db', irgSpec);
    const irg57 = irgExp!.items.find((it) => Math.abs(irgPeaks.mz[it.peak] - 57.07) < 0.01);
    const irg441 = irgExp!.items.find((it) => Math.abs(irgPeaks.mz[it.peak] - 441.292) < 0.01);
    expect(irg57).toBeDefined();
    expect(irg57!.kind).toBe('structure');
    expect(irg57!.formula).toBe('C4H9');
    expect(irg57!.atoms.length).toBe(4);
    expect(irg441).toBeDefined();
    expect(irg441!.kind).toBe('structure');
    expect(irg441!.formula).toBe('C28H42O2P');
    expect(irg441!.atoms.length).toBe(31);

    // Irgaclear XT 386 (Tier 2): m/z 275.18 formula match with -C5H11NO neutral loss
    const xtSpec = repSpecOf('LCAT_MC_POS_0452');
    const xtExp = explanationOf(db, 'db', xtSpec);
    expect(xtExp).not.toBeNull();
    expect(xtExp!.tier).toBe(2);
    expect(xtExp!.atomsCovered).toBe(0);
    expect(xtExp!.totalAtoms).toBe(0);
    const xtPeaks = peaksOf(db, 'db', xtSpec);
    const xt275 = xtExp!.items.find((it) => Math.abs(xtPeaks.mz[it.peak] - 275.175) < 0.01);
    expect(xt275).toBeDefined();
    expect(xt275!.kind).toBe('formula');
    expect(xt275!.formula).toBe('C16H23N2O2');
    expect(xt275!.nlFormula).toBe('C5H11NO');
    expect(xt275!.nlDa).toBeCloseTo(101.084, 2);
    expect(xt275!.atoms).toEqual([]);
  });

  it('fragment explanations: every peak and atom index is strictly in bounds', () => {
    let t1 = 0;
    let t2 = 0;
    for (const kind of ['db', 'std'] as const) {
      const n = kind === 'db' ? db.spec.id.length : db.std.id.length;
      for (let i = 0; i < n; i++) {
        const exp = explanationOf(db, kind, i);
        if (!exp) continue;
        if (exp.tier === 1) t1++;
        else t2++;
        const peaks = peaksOf(db, kind, i);
        const structIdx = kind === 'db' ? db.comp.structure[db.feat.comp[db.spec.feat[i]]] : db.std.structure[i];
        const nAtoms = structIdx >= 0 ? db.structures.atoms[structIdx].length / 2 : 0;
        expect(exp.explainedPeaks).toBeLessThanOrEqual(exp.totalPeaks);
        expect(exp.explainedIntensityPct).toBeGreaterThanOrEqual(0);
        expect(exp.explainedIntensityPct).toBeLessThanOrEqual(100);
        expect(exp.orbitsCovered).toBeLessThanOrEqual(exp.totalOrbits);
        expect(exp.byPeak.size).toBe(exp.items.length);
        const prodPool = db.frag?.products;
        let prevPeak = -1;
        for (const it of exp.items) {
          expect(it.peak).toBeGreaterThan(prevPeak);
          prevPeak = it.peak;
          expect(it.peak).toBeGreaterThanOrEqual(0);
          expect(it.peak).toBeLessThan(peaks.mz.length);
          expect(it.formula.length).toBeGreaterThan(0);
          expect(Number.isFinite(it.theoMz)).toBe(true);
          expect(Number.isFinite(it.ppm)).toBe(true);
          expect(it.color).toBeGreaterThanOrEqual(-1);
          expect(it.color).toBeLessThanOrEqual(7);
          expect(FRAGMENT_MECHANISMS).toContain(it.mech);
          if (it.parentPeak >= 0) {
            expect(it.parentPeak).toBeLessThan(peaks.mz.length);
          }
          if (it.kind === 'structure') {
            expect(exp.tier).toBe(1);
            expect(it.atoms.length).toBeGreaterThan(0);
            expect(it.productIndex).toBe(-1);
            for (const a of it.atoms) {
              expect(a).toBeGreaterThanOrEqual(0);
              expect(a).toBeLessThan(nAtoms);
            }
          } else if (it.kind === 'product') {
            expect(exp.tier).toBe(1);
            expect(it.atoms.length).toBe(0);
            expect(it.color).toBe(-1);
            expect(prodPool).not.toBeNull();
            expect(it.productIndex).toBeGreaterThanOrEqual(0);
            expect(it.productIndex).toBeLessThan(prodPool!.smiles.length);
            expect(it.productLabel.length).toBeGreaterThan(0);
          } else {
            expect(it.atoms.length).toBe(0);
            expect(it.color).toBe(-1);
          }
        }
      }
    }
    expect(t1).toBe(900);
    expect(t2).toBe(4604);
  });

  it('dual-polarity Irganox 1010 TP2/TP1 consolidation, Tier-1 Pos explanations & Metilox rep_mz', () => {
    for (const retired of ['LCAT_E_CMP_0112', 'LCAT_E_CMP_0032', 'LCAT_E_CMP_0037']) {
      expect(db.comp.id).not.toContain(retired);
    }
    const repSpecOf = (fid: string) => {
      const f = db.feat.id.indexOf(fid);
      expect(f).toBeGreaterThanOrEqual(0);
      for (let s = db.specStart[f]; s < db.specStart[f + 1]; s++) {
        if (db.spec.rep[s]) return s;
      }
      return db.specStart[f];
    };
    const featsOf = (cid: string) => {
      const ci = db.comp.id.indexOf(cid);
      expect(ci).toBeGreaterThanOrEqual(0);
      const out: number[] = [];
      for (let i = 0; i < db.feat.id.length; i++) if (db.feat.comp[i] === ci) out.push(i);
      return { ci, out };
    };

    // TP2 (LCAT_E_CMP_0144): C39H60O8, 8 features (3 Neg + 5 Pos), Tier-1 Pos explanation on LCAT_E_POS_0170
    const tp2 = featsOf('LCAT_E_CMP_0144');
    expect(db.strings[db.comp.formula[tp2.ci]]).toBe('C39H60O8');
    expect(db.comp.structure[tp2.ci]).toBeGreaterThanOrEqual(0);
    expect(tp2.out.length).toBe(8);
    expect(tp2.out.filter((i) => db.feat.pol[i] === 1).length).toBe(3);
    expect(tp2.out.filter((i) => db.feat.pol[i] === 0).length).toBe(5);
    const tp2Adducts: [string, string][] = [
      ['LCAT_E_POS_0170', '[M+NH4]+'],
      ['LCAT_E_POS_0285', '[M+Na]+'],
      ['LCAT_E_POS_0341', '[M+K]+'],
      ['LCAT_E_POS_0801', '[M+ACN+NH4]+'],
      ['LCAT_E_POS_0921', '[M+H]+'],
    ];
    for (const [fid, add] of tp2Adducts) {
      const fi = db.feat.id.indexOf(fid);
      expect(db.comp.id[db.feat.comp[fi]]).toBe('LCAT_E_CMP_0144');
      expect(db.vocab.adducts[db.feat.adduct[fi]]).toBe(add);
      expect(db.vocab.levels[db.feat.level[fi]]).toBe('Level_2b');
    }
    const tp2Exp = explanationOf(db, 'db', repSpecOf('LCAT_E_POS_0170'))!;
    expect(tp2Exp).not.toBeNull();
    expect(tp2Exp.tier).toBe(1);
    expect(tp2Exp.explainedIntensityPct).toBe(100);
    expect(tp2Exp.orbitsCovered).toBe(tp2Exp.totalOrbits);
    expect(tp2Exp.precursorOnly).toBe(false);

    // TP1 (LCAT_E_CMP_0141): C56H84O10, 9 features (5 Neg + 4 Pos), 3 containers, Tier-1 Pos explanation on LCAT_E_POS_0064
    const tp1 = featsOf('LCAT_E_CMP_0141');
    expect(db.strings[db.comp.formula[tp1.ci]]).toBe('C56H84O10');
    expect(db.comp.structure[tp1.ci]).toBeGreaterThanOrEqual(0);
    expect(tp1.out.length).toBe(9);
    expect(tp1.out.filter((i) => db.feat.pol[i] === 1).length).toBe(5);
    expect(tp1.out.filter((i) => db.feat.pol[i] === 0).length).toBe(4);
    const tp1ContMask = tp1.out.reduce((m, i) => m | db.feat.cont[i], 0);
    const tp1Conts = db.vocab.containers.filter((_, k) => tp1ContMask & (1 << k)).sort();
    expect(tp1Conts).toEqual(['Axygen', 'Eppendorf', 'Fisher']);
    const tp1Adducts: [string, string][] = [
      ['LCAT_E_POS_0064', '[M+NH4]+'],
      ['LCAT_E_POS_0065', '[M+K]+'],
      ['LCAT_E_POS_0345', '[M+ACN+NH4]+'],
      ['LCAT_E_POS_0072', '[M+Na]+'],
    ];
    for (const [fid, add] of tp1Adducts) {
      const fi = db.feat.id.indexOf(fid);
      expect(db.comp.id[db.feat.comp[fi]]).toBe('LCAT_E_CMP_0141');
      expect(db.vocab.adducts[db.feat.adduct[fi]]).toBe(add);
      expect(db.vocab.levels[db.feat.level[fi]]).toBe('Level_2b');
    }
    const tp1Exp = explanationOf(db, 'db', repSpecOf('LCAT_E_POS_0064'))!;
    expect(tp1Exp).not.toBeNull();
    expect(tp1Exp.tier).toBe(1);
    expect(tp1Exp.explainedIntensityPct).toBe(100);
    expect(tp1Exp.orbitsCovered).toBe(tp1Exp.totalOrbits);
    expect(tp1Exp.precursorOnly).toBe(false);

    // Metilox (LCAT_E_CMP_0042): rep_mz fixed to Grade A [M+NH4]+ (310.23738)
    const metRow = table('compounds').find((r) => r.compound_id === 'LCAT_E_CMP_0042');
    expect(metRow).toBeDefined();
    expect(Number(metRow!.rep_mz)).toBeCloseTo(310.23738, 5);
  });

  it('fragment explanations: Cyclic PDMS D16 canonical series & M+2 gating', () => {
    const repSpecOf = (fid: string) => {
      const f = db.feat.id.indexOf(fid);
      expect(f).toBeGreaterThanOrEqual(0);
      for (let s = db.specStart[f]; s < db.specStart[f + 1]; s++) {
        if (db.spec.rep[s]) return s;
      }
      return db.specStart[f];
    };
    const parseF = (s: string) => {
      const c: Record<string, number> = {};
      for (const m of s.matchAll(/([A-Z][a-z]?)(\d*)/g)) c[m[1]] = (c[m[1]] ?? 0) + (m[2] ? Number(m[2]) : 1);
      return c;
    };

    // Cyclic PDMS D16 [M+NH4]+ (M0): exact canonical PDMS fragment series & honest atomsCovered
    const d16Spec = repSpecOf('LCAT_E_POS_0359');
    const d16Exp = explanationOf(db, 'db', d16Spec);
    expect(d16Exp).not.toBeNull();
    expect(d16Exp!.tier).toBe(1);
    expect(d16Exp!.totalAtoms).toBe(64);
    expect(d16Exp!.atomsCovered).toBeGreaterThan(0);
    expect(d16Exp!.atomsCovered).toBeLessThan(64);

    const d16Peaks = peaksOf(db, 'db', d16Spec);
    const expectedD16: [number, string][] = [
      [73.0468, 'C3H9Si'],
      [221.0840, 'C7H21O2Si3'],
      [239.0946, 'C7H23O3Si3'],
      [281.0506, 'C7H21O4Si4'],
      [299.0612, 'C7H23O5Si4'],
      [355.0693, 'C9H27O5Si5'],
      [429.0879, 'C11H33O6Si6'],
      [503.1065, 'C13H39O7Si7'],
    ];
    for (const [mzTarget, wantFormula] of expectedD16) {
      const hit = d16Exp!.items.find((it) => Math.abs(d16Peaks.mz[it.peak] - mzTarget) < 0.003);
      expect(hit, `expected D16 peak near ${mzTarget}`).toBeDefined();
      expect(hit!.formula).toBe(wantFormula);
    }
    expect(d16Exp!.productCount).toBeGreaterThan(0);
    const d16_355 = d16Exp!.items.find((it) => Math.abs(d16Peaks.mz[it.peak] - 355.0693) < 0.003);
    expect(d16_355).toBeDefined();
    expect(d16_355!.kind).toBe('product');
    expect(d16_355!.productIndex).toBeGreaterThanOrEqual(0);
    expect(d16_355!.productLabel).toContain('D5');
    for (const it of d16Exp!.items) {
      const c = parseF(it.formula);
      const si = c.Si ?? 0;
      const o = c.O ?? 0;
      const cc = c.C ?? 0;
      expect(si).toBeGreaterThanOrEqual(1);
      const validCageO = o === si + 3 && si >= 5 && cc <= 2 * si - 3;
      expect(o <= si + 2 || validCageO).toBe(true);
    }

    // Cyclic PDMS D16 [M+2+NH4]+ (heavy isotopologue): explanation must be gated (null)
    const d16M2Spec = repSpecOf('LCAT_MC_POS_5136');
    expect(explanationOf(db, 'db', d16M2Spec)).toBeNull();
  });

  it('fragment explanations: DB-wide chemistry and mass-accuracy invariants', () => {
    const parseF = (s: string) => {
      const c: Record<string, number> = {};
      for (const m of s.matchAll(/([A-Z][a-z]?)(\d*)/g)) c[m[1]] = (c[m[1]] ?? 0) + (m[2] ? Number(m[2]) : 1);
      return c;
    };
    const isIsoAdduct = (adduct: string) => /\+\d+(?=[+-]|])/.test(adduct);

    let isoLeaks = 0;
    let unknownAdductLeaks = 0;
    let polyPeroxideLeaks = 0;
    let pdmsExcessO = 0;
    let orbitrapGt25 = 0;
    let alkaliHydrocarbon = 0;
    let atomsCovMismatch = 0;

    for (const kind of ['db', 'std'] as const) {
      const n = kind === 'db' ? db.spec.id.length : db.std.id.length;
      for (let i = 0; i < n; i++) {
        const exp = explanationOf(db, kind, i);
        const adduct =
          kind === 'db'
            ? db.vocab.adducts[db.feat.adduct[db.spec.feat[i]]]
            : db.vocab.adducts[db.std.adduct[i]];
        const iso = kind === 'std' ? db.strings[db.std.iso[i]] || 'M0' : 'M0';
        const inst =
          kind === 'db'
            ? db.vocab.instruments[db.spec.inst[i]]
            : db.vocab.instruments[db.std.inst[i]];
        const isOrb = inst === 'Thermo_Exploris240' || inst === 'Thermo_QExactive_HF';

        if (!exp) continue;
        if (iso !== 'M0' || isIsoAdduct(adduct)) isoLeaks++;
        if (adduct.includes('?') || !adduct) unknownAdductLeaks++;

        const parentFormula =
          kind === 'db'
            ? db.strings[db.comp.formula[db.feat.comp[db.spec.feat[i]]]]
            : db.strings[db.std.formula[i]];
        const parentName =
          kind === 'db'
            ? db.strings[db.comp.name[db.feat.comp[db.spec.feat[i]]]]
            : db.strings[db.std.name[i]];
        const parentCat =
          kind === 'db'
            ? db.vocab.categories[db.comp.cat[db.feat.comp[db.spec.feat[i]]]].label
            : 'Authentic Standard';
        const parentCounts = parseF(parentFormula);
        const isPdms = (parentCounts.Si ?? 0) >= 2 || /PDMS/i.test(parentName) || parentCat === 'Siloxane (PDMS)';

        if (exp.tier === 1) {
          const displayed = new Set<number>();
          for (const it of exp.items) {
            if (it.kind === 'structure' && it.atoms.length < exp.totalAtoms - 1) {
              for (const a of it.atoms) displayed.add(a);
            }
          }
          if (exp.atomsCovered !== displayed.size) atomsCovMismatch++;
        }

        for (const it of exp.items) {
          const c = parseF(it.formula);
          const cc = c.C ?? 0;
          const o = c.O ?? 0;
          const si = c.Si ?? 0;
          const na = c.Na ?? 0;
          const k = c.K ?? 0;
          const p = c.P ?? 0;
          const s = c.S ?? 0;
          const hasCoord = o + (c.N ?? 0) + p + s + si + (c.Cl ?? 0) + (c.F ?? 0) > 0;

          if (
            it.kind !== 'artifact' &&
            p === 0 &&
            s === 0 &&
            na === 0 &&
            k === 0 &&
            si === 0 &&
            cc <= 1 &&
            o >= 3 &&
            parentCat !== 'Salt cluster'
          ) {
            polyPeroxideLeaks++;
          }
          if (isPdms) {
            const validCageO = si >= 5 && o === si + 3 && cc <= 2 * si - 3;
            if ((si === 0 && o >= 2) || (si >= 1 && o > si + 2 && !validCageO)) {
              pdmsExcessO++;
            }
          }
          if (isOrb && it.kind !== 'isotope' && Math.abs(it.ppm) > 25.0) {
            orbitrapGt25++;
          }
          if ((na > 0 || k > 0) && cc >= 1 && !hasCoord) {
            alkaliHydrocarbon++;
          }
        }
      }
    }

    expect(isoLeaks).toBe(0);
    expect(unknownAdductLeaks).toBe(0);
    expect(polyPeroxideLeaks).toBe(0);
    expect(pdmsExcessO).toBe(0);
    expect(orbitrapGt25).toBe(0);
    expect(alkaliHydrocarbon).toBe(0);
    expect(atomsCovMismatch).toBe(0);
  });
});

function b64U8(values: number[]): string {
  return Buffer.from(Uint8Array.from(values)).toString('base64');
}

function b64U16(values: number[]): string {
  const buf = Buffer.alloc(values.length * 2);
  for (let i = 0; i < values.length; i++) buf.writeUInt16LE(values[i], i * 2);
  return buf.toString('base64');
}

function b64U32(values: number[]): string {
  const buf = Buffer.alloc(values.length * 4);
  for (let i = 0; i < values.length; i++) buf.writeUInt32LE(values[i], i * 4);
  return buf.toString('base64');
}

function makeMockRawBundle(
  peaks: [number, number][],
  frag: Record<string, unknown>,
  opts?: { pol?: 0 | 1; precMz?: number; nAtoms?: number },
) {
  const pol = opts?.pol ?? 0;
  const precMz = opts?.precMz ?? 450.3789;
  const nAtoms = opts?.nAtoms ?? 6;
  const atomCoords: number[] = [];
  for (let i = 0; i < nAtoms; i++) atomCoords.push(100 + i * 20, 100);
  return {
    schema: 1,
    version: 'v-test',
    counts: { compounds: 1, features: 1, spectra: 1, level1_authentic_standards: 0, feature_container_evidence: 0 },
    vocab: {
      containers: ['Eppendorf'],
      instruments: ['Thermo_Exploris240'],
      actions: ['EXCLUDE_CONFIRMED_EXOGENOUS'],
      levels: ['Level_1'],
      grades: ['A'],
      tiers: ['A_High'],
      elution: ['chromatographic_peak'],
      rtSources: [''],
      categories: [{ code: 'x', label: 'Test' }],
      classes: ['Test'],
      adducts: [pol === 0 ? '[M+NH4]+' : '[M-H]-'],
      sources: [''],
      blankTiers: [''],
      coverage: [''],
      acq: ['DDA'],
      energies: ['HCD30'],
      series: [],
    },
    strings: ['', 'TestCmpd', 'C24H48O6'],
    structures: {
      smiles: ['CCCCCC'],
      inchikey: ['VLKZOEOYAKHREP-UHFFFAOYSA-N'],
      size: [360, 200],
      lines: ['M0 0L10 10'],
      shapes: [''],
      atoms: [atomCoords],
      bonds: [[0, 1, 1, 2]],
    },
    compounds: {
      id: ['C1'],
      name: [1],
      short: [1],
      family: [0],
      formula: [2],
      structure: [0],
      cls: [0],
      cat: [0],
      series: [-1],
      step: [0],
      keller: [0],
      note: [0],
    },
    features: {
      id: ['F1'],
      comp: [0],
      pol: [pol],
      mz: [Math.round(precMz * 1e5)],
      z: [1],
      adduct: [0],
      rt: [5000],
      rtB: [null],
      rtQ: [null],
      rtA: [null],
      rtAs: [0],
      rtE: [null],
      rtEs: [0],
      cont: [1],
      plat: [1],
      action: [0],
      level: [0],
      grade: [0],
      elution: [0],
      source: [0],
      canopus: [0],
      note: [0],
      blank: [0],
      solvent: [0],
      paper: [0],
      conflict: [0],
    },
    evidence: { feat: [], cont: [], plat: [], fc: [], reps: [], grade: [], ms2: [], coverage: [], paper: [] },
    spectra: {
      id: ['S1'],
      feat: [0],
      inst: [0],
      acq: [0],
      ce: [0],
      obs: [Math.round(precMz * 1e5)],
      rtObs: [5000],
      rt: [5000],
      tier: [0],
      purity: [950],
      snr: [500],
      xcos: [null],
      core: [1],
      rep: [1],
      conflict: [0],
      n: [peaks.length],
    },
    standards: {
      id: [],
      inst: [],
      ce: [],
      pol: [],
      group: [],
      n_unit: [],
      name: [],
      short: [],
      formula: [],
      structure: [],
      adduct: [],
      z: [],
      iso: [],
      mz: [],
      obs: [],
      rtObs: [],
      rt: [],
      tier: [],
      purity: [],
      snr: [],
      n: [],
    },
    peaks: {
      count: peaks.length,
      mz: b64U32(peaks.map(([m]) => Math.round(m * 1e5))),
      intensity: b64U32(peaks.map(([, v]) => Math.round(v * 1e3))),
    },
    frag,
    quarantine: [],
    rtAnchors: [],
    rtMaps: {},
  };
}

describe('3-layer fragment explanation decoding', () => {
  it('decodes legacy frag blocks cleanly when optional 3-layer columns are absent', () => {
    const raw = makeMockRawBundle(
      [
        [57.0702, 100],
        [433.3524, 50],
      ],
      {
        formulas: ['', 'C24H49O6', 'C4H9'],
        atomLen: b64U8([0, 4]),
        atomIdx: b64U8([0, 1, 2, 3]),
        tier: b64U8([1]),
        total: b64U16([2]),
        explained: b64U16([1]),
        pct: b64U16([667]),
        atomsCov: b64U8([4]),
        prec: b64U16([1]),
        n: b64U16([1]),
        count: 1,
        peak: b64U16([0]),
        formula: b64U16([2]),
        atoms: b64U16([1]),
        alt: b64U8([2]),
        meta: b64U8([1]), // color = 0, z = 1
      },
      { pol: 0, precMz: 433.3524, nAtoms: 6 },
    );

    const mockDb = decodeBundle(raw);
    expect(mockDb.frag?.products).toBeNull();
    const exp = explanationOf(mockDb, 'db', 0)!;
    expect(exp).not.toBeNull();
    expect(exp.orbitsCovered).toBe(0);
    expect(exp.totalOrbits).toBe(0);
    expect(exp.precursorOnly).toBe(false);
    expect(exp.lowPurityOrChimeric).toBe(false);
    expect(exp.qtofRingingFiltered).toBe(false);
    expect(exp.directCount).toBe(1);
    expect(exp.productCount).toBe(0);
    expect(exp.items[0]).toMatchObject({
      kind: 'structure',
      formula: 'C4H9',
      mech: 'none',
      symmetryOnly: false,
      parentPeak: -1,
      cascadeLabel: '',
      adductLoss: '',
      productIndex: -1,
      productLabel: '',
      color: 0,
      alternatives: 2,
    });
  });

  it('decodes structure, product, cascade, isotope, monomer-relative NL, and symmetryOnly fields', () => {
    // Peaks:
    // 0: 77.0386  (C6H5+, structure, symmetryOnly=true, alt=2, color=0)
    // 1: 105.0447 (C6H5N2+, product #1 Benzenediazonium, n2_adduct from peak 0)
    // 2: 233.0444 (C12H9O5+, structure, color=1)
    // 3: 215.0339 (C12H7O4+, formula, secondary_nl from peak 2 -> -H2O)
    // 4: 355.0699 (C9H27O5Si5+, product #0 Cyclic [D5-CH3]+, cyclization)
    // 5: 356.0695 (C9H27O5Si5+ 29Si M+1 isotope of peak 4)
    // 6: 373.0805 (C9H29O6Si5+, product #2 Hydrated [D5-CH3+H2O]+, h2o_adduct from peak 4)
    // 7: 349.2949 (C19H41O5+, structure with adductLoss='NH3', monomer-relative NL = C5H8O)
    // 8: 433.3524 (C24H49O6+, structure with adductLoss='NH3', intact monomer -> nlFormula='')
    // 9: 450.3789 (C24H52NO6+, precursor, structure with all 6 atoms -> excluded from directCount)
    const peaks: [number, number][] = [
      [77.0386, 40],
      [105.0447, 25],
      [233.0444, 60],
      [215.0339, 30],
      [355.0699, 100],
      [356.0695, 22],
      [373.0805, 18],
      [349.2949, 55],
      [433.3524, 35],
      [450.3789, 80],
    ];
    const formulas = [
      '',
      'C24H52NO6', // 1 prec
      'C24H49O6', // 2 precMono ([M+H]+)
      'NH3', // 3 adductLoss
      'C6H5', // 4
      'C6H5N2', // 5
      'C12H9O5', // 6
      'C12H7O4', // 7
      'C9H27O5Si5', // 8
      'C9H29O6Si5', // 9
      'C19H41O5', // 10
    ];
    const raw = makeMockRawBundle(
      peaks,
      {
        formulas,
        atomLen: b64U8([0, 3, 4, 6]),
        atomIdx: b64U8([0, 1, 2, 1, 2, 3, 4, 0, 1, 2, 3, 4, 5]),
        products: {
          size: [360, 200],
          smiles: ['C[Si]1(C)O[Si](C)(C)O[Si+](C)O1', 'c1ccc([N+]#N)cc1', 'C[Si]1(C)O[Si](C)([OH2+])O1'],
          labels: ['Cyclic [D5−CH₃]⁺', 'Benzenediazonium [Ph+N₂]⁺', 'Hydrated [D5−CH₃+H₂O]⁺'],
          lines: ['M1 1L9 9', 'M2 2L8 8', 'M3 3L7 7'],
          shapes: ['', '', ''],
        },
        tier: b64U8([1]),
        total: b64U16([9]),
        explained: b64U16([9]),
        pct: b64U16([955]),
        atomsCov: b64U8([5]),
        orbitsCov: b64U8([3]),
        orbitsTot: b64U8([3]),
        specFlags: b64U8([0x06]), // lowPurityOrChimeric | qtofRingingFiltered
        prec: b64U16([1]),
        precMono: b64U16([2]),
        n: b64U16([10]),
        count: 10,
        peak: b64U16([0, 1, 2, 3, 4, 5, 6, 7, 8, 9]),
        formula: b64U16([4, 5, 6, 7, 8, 8, 9, 10, 2, 1]),
        atoms: b64U16([1, 0, 2, 0, 0, 0, 0, 2, 3, 3]),
        alt: b64U8([2, 0, 0, 0, 0, 0, 0, 1, 0, 0]),
        meta: b64U8([1, 0, 2, 0, 0, 0, 0, 3, 0, 0]),
        // mech codes: 0=none, 1=precursor, 2=secondary_nl, 3=cyclization, 6=h2o_adduct, 7=n2_adduct, 8=isotope
        mech: b64U8([0x10 | 0, 7, 0, 2, 3, 8, 6, 0, 0, 1]),
        prod: b64U16([0, 2, 0, 0, 1, 0, 3, 0, 0, 0]),
        parent: b64U16([0, 1, 0, 3, 0, 5, 5, 0, 0, 0]),
        adductLoss: b64U16([0, 0, 0, 0, 0, 0, 0, 3, 3, 0]),
      },
      { pol: 0, precMz: 450.3789, nAtoms: 6 },
    );

    const mockDb = decodeBundle(raw);
    const exp = explanationOf(mockDb, 'db', 0)!;
    expect(exp).not.toBeNull();
    expect(exp.orbitsCovered).toBe(3);
    expect(exp.totalOrbits).toBe(3);
    expect(exp.precursorOnly).toBe(false);
    expect(exp.lowPurityOrChimeric).toBe(true);
    expect(exp.qtofRingingFiltered).toBe(true);
    // 4 direct structural fragments (peaks 0, 2, 7, 8); peak 9 is mech='precursor' so excluded
    expect(exp.directCount).toBe(4);
    // 3 Layer-3 products (peaks 1, 4, 6)
    expect(exp.productCount).toBe(3);

    // Peak 0: structure + symmetryOnly
    expect(exp.byPeak.get(0)).toMatchObject({
      kind: 'structure',
      mech: 'none',
      symmetryOnly: true,
      alternatives: 2,
      color: 0,
      productIndex: -1,
    });

    // Peak 1: HCD +N2 adduct product with cascade & skipped NL
    expect(exp.byPeak.get(1)).toMatchObject({
      kind: 'product',
      mech: 'n2_adduct',
      parentPeak: 0,
      cascadeLabel: 'from 77.04 + N₂',
      productIndex: 1,
      productLabel: 'Benzenediazonium [Ph+N₂]⁺',
      nlFormula: '',
      nlDa: 0,
    });

    // Peak 3: secondary_nl with formula-delta subscript cascade
    expect(exp.byPeak.get(3)).toMatchObject({
      kind: 'formula',
      mech: 'secondary_nl',
      parentPeak: 2,
      cascadeLabel: 'from 233.04 · −H₂O',
    });

    // Peak 4: Layer-3 cyclic product
    expect(exp.byPeak.get(4)).toMatchObject({
      kind: 'product',
      mech: 'cyclization',
      productIndex: 0,
      productLabel: 'Cyclic [D5−CH₃]⁺',
    });

    // Peak 5: 29Si-rich M+1 isotope satellite (accurate theoMz, skipped NL)
    const iso = exp.byPeak.get(5)!;
    expect(iso.kind).toBe('isotope');
    expect(iso.mech).toBe('isotope');
    expect(iso.parentPeak).toBe(4);
    expect(iso.cascadeLabel).toBe('M+1 of 355.07');
    expect(iso.nlFormula).toBe('');
    expect(iso.nlDa).toBe(0);
    expect(Math.abs(iso.ppm)).toBeLessThan(5);

    // Peak 6: C-trap +H2O adduct product
    expect(exp.byPeak.get(6)).toMatchObject({
      kind: 'product',
      mech: 'h2o_adduct',
      parentPeak: 4,
      cascadeLabel: 'from 355.07 + H₂O',
      productIndex: 2,
      productLabel: 'Hydrated [D5−CH₃+H₂O]⁺',
    });

    // Peak 7: monomer-relative neutral loss (-NH3 - C5H8O, NOT lumped into C5H11NO)
    const monoFrag = exp.byPeak.get(7)!;
    expect(monoFrag.adductLoss).toBe('NH3');
    expect(monoFrag.nlFormula).toBe('C5H8O');
    expect(monoFrag.nlDa).toBeCloseTo(84.0575, 3);

    // Peak 8: [M+H]+ from [M+NH4]+ -> adductLoss='NH3', nlFormula=''
    const monoIntact = exp.byPeak.get(8)!;
    expect(monoIntact.adductLoss).toBe('NH3');
    expect(monoIntact.nlFormula).toBe('');
    expect(monoIntact.nlDa).toBe(0);
  });

  it('decodes negative-mode CrOx instrument background artifacts with accurate Cr mass', () => {
    const raw = makeMockRawBundle(
      [
        [99.9258, 15],
        [283.2643, 100],
      ],
      {
        formulas: ['', 'C18H35O2', 'CrO3'],
        atomLen: b64U8([0]),
        atomIdx: b64U8([]),
        tier: b64U8([2]),
        total: b64U16([1]),
        explained: b64U16([1]),
        pct: b64U16([1000]),
        atomsCov: b64U8([0]),
        orbitsCov: b64U8([0]),
        orbitsTot: b64U8([0]),
        specFlags: b64U8([0x01]), // precursorOnly
        prec: b64U16([1]),
        precMono: b64U16([0]),
        n: b64U16([2]),
        count: 2,
        peak: b64U16([0, 1]),
        formula: b64U16([2, 1]),
        atoms: b64U16([0, 0]),
        alt: b64U8([0, 0]),
        meta: b64U8([0, 0]),
        mech: b64U8([10, 1]), // inst_bg, precursor
        prod: b64U16([0, 0]),
        parent: b64U16([0, 0]),
        adductLoss: b64U16([0, 0]),
      },
      { pol: 1, precMz: 283.2643, nAtoms: 0 },
    );

    const mockDb = decodeBundle(raw);
    const exp = explanationOf(mockDb, 'db', 0)!;
    expect(exp.precursorOnly).toBe(true);
    const art = exp.byPeak.get(0)!;
    expect(art.kind).toBe('artifact');
    expect(art.mech).toBe('inst_bg');
    expect(art.theoMz).toBeCloseTo(99.9258, 4);
    expect(Math.abs(art.ppm)).toBeLessThan(1);
    expect(art.nlFormula).toBe('');
    expect(art.nlDa).toBe(0);
  });
});
