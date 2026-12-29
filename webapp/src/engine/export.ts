import { writeSpectrum } from './spectra-io';
import { quoteField, withBom } from './table';
import type { Db } from './types';

const HEAD = [
  'feature_id', 'compound_id', 'name', 'short_name', 'formula', 'mz', 'charge', 'adduct', 'polarity', 'rt_min', 'action',
  'annotation_level', 'grade', 'class', 'elution', 'containers', 'platforms', 'n_spectra', 'inchikey', 'smiles', 'db_version',
];

/** Entries of the database as a CSV table. */
export function featuresCsv(db: Db, features: ArrayLike<number>): string {
  const { feat, comp, strings, structures, vocab } = db;
  const names = (mask: number, all: string[]) => all.filter((_, k) => mask & (1 << k)).join('+');
  const out = [HEAD.join(',')];
  for (let k = 0; k < features.length; k++) {
    const f = features[k];
    const c = feat.comp[f];
    const s = comp.structure[c];
    out.push(
      [
        feat.id[f], comp.id[c], strings[comp.name[c]], strings[comp.short[c]], strings[comp.formula[c]], feat.mz[f].toFixed(5), feat.z[f],
        vocab.adducts[feat.adduct[f]], feat.pol[f] ? 'Neg' : 'Pos', Number.isFinite(feat.rt[f]) ? feat.rt[f].toFixed(3) : '',
        vocab.actions[feat.action[f]], vocab.levels[feat.level[f]], vocab.grades[feat.grade[f]], vocab.categories[comp.cat[c]].label,
        vocab.elution[feat.elution[f]], names(feat.cont[f], vocab.containers), names(feat.plat[f], vocab.instruments),
        db.specStart[f + 1] - db.specStart[f], s >= 0 ? structures.inchikey[s] : '', s >= 0 ? structures.smiles[s] : '', db.version,
      ]
        .map((v) => quoteField(v, ','))
        .join(','),
    );
  }
  return withBom(`${out.join('\r\n')}\r\n`);
}

/** All usable spectra of the given entries. Low-signal spectra are left out, as in the released libraries. */
export function featuresSpectra(db: Db, features: ArrayLike<number>, format: 'msp' | 'mgf'): string[] {
  const low = db.vocab.tiers.indexOf('C_LowSignal');
  const out: string[] = [];
  for (let k = 0; k < features.length; k++) {
    for (let i = db.specStart[features[k]]; i < db.specStart[features[k] + 1]; i++) {
      if (db.spec.tier[i] !== low) out.push(writeSpectrum(db, i, format), '\n');
    }
  }
  return out;
}
