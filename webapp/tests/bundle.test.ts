import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { RELEASES } from '../src/content/releases';
import { peaksOf } from '../src/engine/bundle';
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
});
