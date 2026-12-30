import type {
  Db,
  FragBlock,
  FragmentAnnotation,
  FragmentMechanism,
  Pol,
  ProductStructures,
  SpectrumExplanation,
  Structures,
} from './types';

type Ints = (number | null)[];

/** Ordered mechanism enum matching FRAG_MECH codes 0..10 in fragment_explainer.py. */
export const FRAGMENT_MECHANISMS: readonly FragmentMechanism[] = [
  'none',
  'precursor',
  'secondary_nl',
  'cyclization',
  'rearrangement',
  'unsat_series',
  'h2o_adduct',
  'n2_adduct',
  'isotope',
  'radical',
  'inst_bg',
] as const;

/** IUPAC monoisotopic atomic masses (Da), matching fragment_explainer.py. */
const ELEM_MASS: Record<string, number> = {
  C: 12.0,
  H: 1.00782503223,
  N: 14.00307400443,
  O: 15.99491461957,
  P: 30.97376199842,
  S: 31.9720711744,
  Si: 27.97692653465,
  Na: 22.989769282,
  K: 38.9637064864,
  Cl: 34.968852682,
  F: 18.99840316273,
  Ca: 39.962590863,
  Br: 78.9183376,
  B: 11.00930536,
  I: 126.9044719,
  Cr: 51.94050623,
};
const ELECTRON_MASS = 0.000548579909;
const SUB_DIGITS = '₀₁₂₃₄₅₆₇₈₉';

function subscriptFormula(f: string): string {
  return f.replace(/\d/g, (d) => SUB_DIGITS[Number(d)]);
}

/** Dominant monoisotopic-to-M+k mass shift (Da) for an isotope satellite ion. */
function isotopeMassShift(counts: Record<string, number>, step: number): number {
  if (step === 1) {
    // 29Si (+0.99957 Da, 4.68%) dominates over 13C (+1.00335 Da, 1.07%) in PDMS/siloxanes.
    if ((counts.Si ?? 0) * 4.68 > (counts.C ?? 0) * 1.07) return 0.999568;
    return 1.0033548;
  }
  if (step === 2) {
    if ((counts.Cl ?? 0) > 0) return 1.99705;
    if ((counts.Br ?? 0) > 0) return 1.99795;
    if ((counts.Si ?? 0) > 0) return 1.99684;
    if ((counts.S ?? 0) > 0) return 1.9958;
    return 2.00671;
  }
  return step * 1.0033548;
}

function parseFormula(s: string): Record<string, number> {
  const out: Record<string, number> = {};
  const re = /([A-Z][a-z]?)(\d*)/g;
  let m: RegExpExecArray | null;
  while ((m = re.exec(s)) !== null) {
    const el = m[1];
    const n = m[2] ? Number(m[2]) : 1;
    out[el] = (out[el] ?? 0) + n;
  }
  return out;
}

function formulaMass(counts: Record<string, number>): number {
  let mass = 0;
  for (const el in counts) mass += (ELEM_MASS[el] ?? 0) * counts[el];
  return mass;
}

function formatHill(counts: Record<string, number>): string {
  const parts: string[] = [];
  const rest: string[] = [];
  if ((counts.C ?? 0) > 0) {
    parts.push(counts.C === 1 ? 'C' : `C${counts.C}`);
    if ((counts.H ?? 0) > 0) parts.push(counts.H === 1 ? 'H' : `H${counts.H}`);
    for (const el in counts) if (el !== 'C' && el !== 'H' && counts[el] > 0) rest.push(el);
  } else {
    for (const el in counts) if (counts[el] > 0) rest.push(el);
  }
  rest.sort();
  for (const el of rest) parts.push(counts[el] === 1 ? el : `${el}${counts[el]}`);
  return parts.join('');
}

function neutralLoss(prec: Record<string, number>, ion: Record<string, number>): { da: number; formula: string } {
  const diff: Record<string, number> = {};
  let nonEmpty = false;
  for (const el in ion) {
    if (ion[el] > (prec[el] ?? 0)) return { da: 0, formula: '' };
  }
  for (const el in prec) {
    const d = prec[el] - (ion[el] ?? 0);
    if (d < 0) return { da: 0, formula: '' };
    if (d > 0) {
      diff[el] = d;
      nonEmpty = true;
    }
  }
  if (!nonEmpty) return { da: 0, formula: '' };
  return { da: formulaMass(diff), formula: formatHill(diff) };
}

/** Integers from the bundle -> floats. Missing values become NaN. */
function scale(col: Ints, factor: number): Float64Array {
  const out = new Float64Array(col.length);
  for (let i = 0; i < col.length; i++) {
    const v = col[i];
    out[i] = v === null ? NaN : v / factor;
  }
  return out;
}

function decodeBytes(b64: string): Uint8Array {
  const bin = atob(b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  return bytes;
}

function decodeU8(b64: string, count: number): Uint8Array {
  const bytes = decodeBytes(b64);
  if (bytes.length !== count) throw new Error('Damaged data file (u8 block)');
  return bytes;
}

function decodeU16(b64: string, count: number): Uint16Array {
  const bytes = decodeBytes(b64);
  if (bytes.length !== count * 2) throw new Error('Damaged data file (u16 block)');
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const out = new Uint16Array(count);
  for (let i = 0; i < count; i++) out[i] = view.getUint16(i * 2, true);
  return out;
}

function decodeU32(b64: string, count: number, factor: number): Float64Array {
  const bytes = decodeBytes(b64);
  if (bytes.length !== count * 4) throw new Error('Damaged data file (peak block)');
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const out = new Float64Array(count);
  for (let i = 0; i < count; i++) out[i] = view.getUint32(i * 4, true) / factor;
  return out;
}

/* eslint-disable @typescript-eslint/no-explicit-any */
function decodeFrag(rf: any, nAllSpec: number): FragBlock | null {
  if (!rf) return null;
  const count = Number(rf.count ?? 0);
  const atomLen = decodeBytes(rf.atomLen);
  const atomIdx = decodeBytes(rf.atomIdx);
  const atomSets: number[][] = new Array(atomLen.length);
  let pos = 0;
  for (let i = 0; i < atomLen.length; i++) {
    const len = atomLen[i];
    const set = new Array<number>(len);
    for (let j = 0; j < len; j++) set[j] = atomIdx[pos + j];
    atomSets[i] = set;
    pos += len;
  }
  if (pos !== atomIdx.length) throw new Error('Damaged data file (atom sets)');

  const n = decodeU16(rf.n, nAllSpec);
  const start = new Uint32Array(nAllSpec + 1);
  for (let i = 0; i < nAllSpec; i++) start[i + 1] = start[i] + n[i];
  if (start[nAllSpec] !== count) throw new Error('Damaged data file (fragment count)');

  const rawProducts = rf.products;
  const products: ProductStructures | null =
    rawProducts && Array.isArray(rawProducts.smiles)
      ? {
          size: rawProducts.size as [number, number],
          smiles: rawProducts.smiles as string[],
          labels: (rawProducts.labels ?? []) as string[],
          lines: (rawProducts.lines ?? []) as string[],
          shapes: (rawProducts.shapes ?? []) as string[],
        }
      : null;

  return {
    formulas: rf.formulas as string[],
    atomSets,
    products,
    tier: decodeU8(rf.tier, nAllSpec),
    total: decodeU16(rf.total, nAllSpec),
    explained: decodeU16(rf.explained, nAllSpec),
    pct: decodeU16(rf.pct, nAllSpec),
    atomsCov: decodeU8(rf.atomsCov, nAllSpec),
    orbitsCov: rf.orbitsCov != null ? decodeU8(rf.orbitsCov, nAllSpec) : new Uint8Array(nAllSpec),
    orbitsTot: rf.orbitsTot != null ? decodeU8(rf.orbitsTot, nAllSpec) : new Uint8Array(nAllSpec),
    specFlags: rf.specFlags != null ? decodeU8(rf.specFlags, nAllSpec) : new Uint8Array(nAllSpec),
    prec: decodeU16(rf.prec, nAllSpec),
    precMono: rf.precMono != null ? decodeU16(rf.precMono, nAllSpec) : new Uint16Array(nAllSpec),
    start,
    peak: decodeU16(rf.peak, count),
    formula: decodeU16(rf.formula, count),
    atoms: decodeU16(rf.atoms, count),
    alt: decodeU8(rf.alt, count),
    meta: decodeU8(rf.meta, count),
    mech: rf.mech != null ? decodeU8(rf.mech, count) : new Uint8Array(count),
    prod: rf.prod != null ? decodeU16(rf.prod, count) : new Uint16Array(count),
    parent: rf.parent != null ? decodeU16(rf.parent, count) : new Uint16Array(count),
    adductLoss: rf.adductLoss != null ? decodeU16(rf.adductLoss, count) : new Uint16Array(count),
  };
}

/** Row offsets for a column that is sorted by its group index. */
function offsets(groups: ArrayLike<number>, nGroups: number): Uint32Array {
  const start = new Uint32Array(nGroups + 1);
  for (let i = 0; i < groups.length; i++) start[groups[i] + 1]++;
  for (let g = 0; g < nGroups; g++) start[g + 1] += start[g];
  return start;
}

/* eslint-disable @typescript-eslint/no-explicit-any */
export function decodeBundle(raw: any): Db {
  if (raw?.schema !== 1) throw new Error('Unknown data file format');
  const f = raw.features;
  const s = raw.spectra;
  const t = raw.standards;
  const nFeat = f.id.length;
  const nComp = raw.compounds.id.length;

  const lengths: number[] = [...s.n, ...t.n];
  const peakStart = new Uint32Array(lengths.length + 1);
  for (let i = 0; i < lengths.length; i++) peakStart[i + 1] = peakStart[i] + lengths[i];
  if (peakStart[lengths.length] !== raw.peaks.count) throw new Error('Damaged data file (peak count)');

  const compStart = offsets(f.comp, nComp);
  const compFeat = new Uint32Array(nFeat);
  const fill = compStart.slice();
  for (let i = 0; i < nFeat; i++) compFeat[fill[f.comp[i]]++] = i;

  const rawStruct = raw.structures;
  const structures: Structures = {
    smiles: rawStruct.smiles,
    inchikey: rawStruct.inchikey,
    size: rawStruct.size,
    lines: rawStruct.lines,
    shapes: rawStruct.shapes,
    atoms: (rawStruct.atoms ?? []).map((arr: number[]) => {
      const out = new Float32Array(arr.length);
      for (let i = 0; i < arr.length; i++) out[i] = arr[i] / 10;
      return out;
    }),
    bonds: (rawStruct.bonds ?? []).map((arr: number[]) => Uint16Array.from(arr)),
  };

  return {
    version: raw.version,
    counts: raw.counts,
    vocab: raw.vocab,
    strings: raw.strings,
    structures,
    comp: raw.compounds,
    feat: {
      ...f,
      pol: f.pol as Pol[],
      mz: scale(f.mz, 1e5),
      rt: scale(f.rt, 1e3),
      rtB: scale(f.rtB, 1e3),
      rtQ: scale(f.rtQ, 1e3),
      rtA: scale(f.rtA, 1e3),
      rtE: scale(f.rtE, 1e3),
    },
    evid: { ...raw.evidence, fc: scale(raw.evidence.fc, 1e2) },
    spec: {
      ...s,
      obs: scale(s.obs, 1e5),
      rtObs: scale(s.rtObs, 1e3),
      rt: scale(s.rt, 1e3),
      purity: scale(s.purity, 1e3),
      snr: scale(s.snr, 10),
      xcos: scale(s.xcos, 1e3),
    },
    std: {
      ...t,
      mz: scale(t.mz, 1e5),
      obs: scale(t.obs, 1e5),
      rtObs: scale(t.rtObs, 1e3),
      rt: scale(t.rt, 1e3),
      purity: scale(t.purity, 1e3),
      snr: scale(t.snr, 10),
    },
    peakMz: decodeU32(raw.peaks.mz, raw.peaks.count, 1e5),
    peakInt: decodeU32(raw.peaks.intensity, raw.peaks.count, 1e3),
    peakStart,
    specStart: offsets(s.feat, nFeat),
    evidStart: offsets(raw.evidence.feat, nFeat),
    compStart,
    compFeat,
    frag: decodeFrag(raw.frag, lengths.length),
    quarantine: raw.quarantine,
    rtAnchors: raw.rtAnchors ?? [],
    rtMaps: raw.rtMaps ?? {},
  };
}

/** Peaks of spectrum `i`; standards follow the DB spectra. */
export function peaksOf(db: Db, kind: 'db' | 'std', i: number) {
  const k = kind === 'db' ? i : db.spec.id.length + i;
  const a = db.peakStart[k];
  const b = db.peakStart[k + 1];
  return { mz: db.peakMz.subarray(a, b), int: db.peakInt.subarray(a, b) };
}

/** Precomputed MS/MS fragment explanation (Tier 1 structure or Tier 2 formula), or null. */
export function explanationOf(db: Db, kind: 'db' | 'std', index: number): SpectrumExplanation | null {
  const frag = db.frag;
  if (!frag) return null;
  if (index < 0) return null;
  const nSpec = db.spec.id.length;
  if (kind === 'db' ? index >= nSpec : index >= db.std.id.length) return null;
  const k = kind === 'db' ? index : nSpec + index;
  const tierRaw = frag.tier[k];
  if (tierRaw !== 1 && tierRaw !== 2) return null;
  const tier: 1 | 2 = tierRaw;

  let pol: Pol;
  let precZ: number;
  let precMzRef: number;
  let structIdx: number;
  if (kind === 'db') {
    const feat = db.spec.feat[index];
    const comp = db.feat.comp[feat];
    pol = db.feat.pol[feat];
    precZ = db.feat.z[feat] || 1;
    precMzRef = db.feat.mz[feat];
    structIdx = db.comp.structure[comp];
  } else {
    pol = db.std.pol[index];
    precZ = db.std.z[index] || 1;
    precMzRef = db.std.mz[index];
    structIdx = db.std.structure[index];
  }

  const totalAtoms =
    tier === 1 && structIdx >= 0 && structIdx < db.structures.atoms.length
      ? db.structures.atoms[structIdx].length / 2
      : 0;
  const sign = pol === 0 ? 1 : -1;
  const peaks = peaksOf(db, kind, index);
  const precStr = frag.formulas[frag.prec[k]];
  const precCounts = precStr ? parseFormula(precStr) : null;
  const precMonoIdx = frag.precMono[k];
  const precMonoStr = precMonoIdx > 0 ? frag.formulas[precMonoIdx] : '';
  const precMonoCounts = precMonoStr ? parseFormula(precMonoStr) : null;
  const prodPool = frag.products ?? null;
  const nProducts = prodPool ? prodPool.smiles.length : 0;

  const a = frag.start[k];
  const b = frag.start[k + 1];
  const nItems = b - a;
  const items: FragmentAnnotation[] = new Array(nItems);
  const countsList: Record<string, number>[] = new Array(nItems);
  const chargesList = new Uint8Array(nItems);
  const byPeak = new Map<number, FragmentAnnotation>();
  let directCount = 0;
  let productCount = 0;

  for (let j = a; j < b; j++) {
    const idx = j - a;
    const peak = frag.peak[j];
    const formula = frag.formulas[frag.formula[j]];
    const aIdx = frag.atoms[j];
    const atoms = frag.atomSets[aIdx];
    const meta = frag.meta[j];
    const color = (meta & 0x0f) - 1;
    const z = ((meta >> 4) & 0x03) + 1;
    const isoPrec = (meta & 0x40) !== 0;

    const mechByte = frag.mech[j];
    const mech: FragmentMechanism = FRAGMENT_MECHANISMS[mechByte & 0x0f] ?? 'none';
    const symmetryOnly = (mechByte & 0x10) !== 0;

    const prodRaw = frag.prod[j];
    const productIndex = prodRaw > 0 && prodRaw - 1 < nProducts ? prodRaw - 1 : -1;
    const productLabel = productIndex >= 0 && prodPool ? (prodPool.labels[productIndex] ?? '') : '';

    const parentRaw = frag.parent[j];
    const parentPeak = parentRaw > 0 && parentRaw - 1 < peaks.mz.length ? parentRaw - 1 : -1;

    const adductLossIdx = frag.adductLoss[j];
    const adductLoss = adductLossIdx > 0 ? (frag.formulas[adductLossIdx] ?? '') : '';

    let annKind: FragmentAnnotation['kind'];
    if (mech === 'isotope') annKind = 'isotope';
    else if (mech === 'inst_bg') annKind = 'artifact';
    else if (aIdx > 0) annKind = 'structure';
    else if (productIndex >= 0) annKind = 'product';
    else annKind = 'formula';

    if (annKind === 'structure' && mech !== 'precursor') directCount++;
    else if (annKind === 'product') productCount++;

    const ionCounts = parseFormula(formula);
    countsList[idx] = ionCounts;
    chargesList[idx] = z;

    const obsMz = peaks.mz[peak];
    const baseTheoMz =
      isoPrec && Number.isFinite(precMzRef)
        ? precMzRef
        : (formulaMass(ionCounts) - sign * z * ELECTRON_MASS) / z;
    let theoMz = baseTheoMz;
    if (mech === 'isotope') {
      const refMz = parentPeak >= 0 ? peaks.mz[parentPeak] : baseTheoMz;
      const step = Math.max(1, Math.round((obsMz - refMz) * z));
      theoMz = baseTheoMz + isotopeMassShift(ionCounts, step) / z;
    }
    const ppm = theoMz > 0 ? ((obsMz - theoMz) / theoMz) * 1e6 : 0;

    const skipNl = isoPrec || z !== precZ || mech === 'isotope' || mech === 'inst_bg' || mech === 'n2_adduct';
    let nlDa = 0;
    let nlFormula = '';
    if (!skipNl) {
      const nlBase = adductLoss && precMonoCounts ? precMonoCounts : precCounts;
      if (nlBase) {
        const nl = neutralLoss(nlBase, ionCounts);
        nlDa = nl.da;
        nlFormula = nl.formula;
      }
    }

    const ann: FragmentAnnotation = {
      peak,
      kind: annKind,
      formula,
      theoMz,
      ppm,
      nlDa,
      nlFormula,
      atoms,
      alternatives: frag.alt[j],
      color,
      mech,
      symmetryOnly,
      parentPeak,
      cascadeLabel: '',
      adductLoss,
      productIndex,
      productLabel,
    };
    items[idx] = ann;
    byPeak.set(peak, ann);
  }

  // Pass 2: derive human-readable cascade / origin labels now that byPeak is populated.
  const countsByPeak = new Map<number, Record<string, number>>();
  for (let i = 0; i < nItems; i++) countsByPeak.set(items[i].peak, countsList[i]);

  for (let i = 0; i < nItems; i++) {
    const ann = items[i];
    if (ann.parentPeak < 0 || ann.parentPeak >= peaks.mz.length) continue;
    const parentObsMz = peaks.mz[ann.parentPeak];
    const obsMz = peaks.mz[ann.peak];
    if (ann.mech === 'isotope') {
      const step = Math.max(1, Math.round((obsMz - parentObsMz) * chargesList[i]));
      ann.cascadeLabel = `M+${step} of ${parentObsMz.toFixed(2)}`;
    } else if (ann.mech === 'h2o_adduct') {
      ann.cascadeLabel = `from ${parentObsMz.toFixed(2)} + H₂O`;
    } else if (ann.mech === 'n2_adduct') {
      ann.cascadeLabel = `from ${parentObsMz.toFixed(2)} + N₂`;
    } else if (ann.mech === 'secondary_nl') {
      const parentCounts = countsByPeak.get(ann.parentPeak);
      const delta = parentCounts ? neutralLoss(parentCounts, countsList[i]) : { da: 0, formula: '' };
      if (delta.formula) {
        ann.cascadeLabel = `from ${parentObsMz.toFixed(2)} · −${subscriptFormula(delta.formula)}`;
      } else {
        const dm = parentObsMz - obsMz;
        ann.cascadeLabel =
          dm > 0.5 ? `from ${parentObsMz.toFixed(2)} · −${dm.toFixed(2)} Da` : `from ${parentObsMz.toFixed(2)}`;
      }
    }
  }

  const specFlags = frag.specFlags[k];

  return {
    tier,
    totalPeaks: frag.total[k],
    explainedPeaks: frag.explained[k],
    explainedIntensityPct: frag.pct[k] / 10,
    atomsCovered: frag.atomsCov[k],
    totalAtoms,
    orbitsCovered: frag.orbitsCov[k],
    totalOrbits: frag.orbitsTot[k],
    precursorOnly: (specFlags & 0x01) !== 0,
    lowPurityOrChimeric: (specFlags & 0x02) !== 0,
    qtofRingingFiltered: (specFlags & 0x04) !== 0,
    directCount,
    productCount,
    items,
    byPeak,
  };
}
