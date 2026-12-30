import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { RELEASES } from '../src/content/releases';
import { explanationOf, peaksOf } from '../src/engine/bundle';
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
        expect(exp.byPeak.size).toBe(exp.items.length);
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
          if (it.kind === 'structure') {
            expect(exp.tier).toBe(1);
            expect(it.atoms.length).toBeGreaterThan(0);
            for (const a of it.atoms) {
              expect(a).toBeGreaterThanOrEqual(0);
              expect(a).toBeLessThan(nAtoms);
            }
          } else {
            expect(it.atoms.length).toBe(0);
            expect(it.color).toBe(-1);
          }
        }
      }
    }
    expect(t1).toBe(861);
    expect(t2).toBe(4604);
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
    for (const it of d16Exp!.items) {
      const c = parseF(it.formula);
      const si = c.Si ?? 0;
      const o = c.O ?? 0;
      expect(si).toBeGreaterThanOrEqual(1);
      expect(o).toBeLessThanOrEqual(si + 2);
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
            if (it.kind === 'structure' && it.atoms.length < exp.totalAtoms) {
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

          if (p === 0 && s === 0 && na === 0 && k === 0 && si === 0 && cc <= 1 && o >= 3 && parentCat !== 'Salt cluster') {
            polyPeroxideLeaks++;
          }
          if (isPdms && ((si === 0 && o >= 2) || (si >= 1 && o > si + 2))) {
            pdmsExcessO++;
          }
          if (isOrb && Math.abs(it.ppm) > 25.0) {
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
