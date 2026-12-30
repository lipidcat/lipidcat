/** Shared types for the data bundle and the search engine. */

/** 0 = positive, 1 = negative */
export type Pol = 0 | 1;

export interface Vocab {
  containers: string[];
  instruments: string[];
  actions: string[];
  levels: string[];
  grades: string[];
  tiers: string[];
  elution: string[];
  rtSources: string[];
  categories: { code: string; label: string }[];
  classes: string[];
  adducts: string[];
  sources: string[];
  blankTiers: string[];
  coverage: string[];
  acq: string[];
  energies: string[];
  series: string[];
}

export interface Structures {
  smiles: string[];
  inchikey: string[];
  /** canvas size of the drawings, px */
  size: [number, number];
  /** stroked bonds / filled shapes, as SVG path data */
  lines: string[];
  shapes: string[];
  /** heavy-atom 2D pixel coordinates [x0, y0, x1, y1, ...] per structure */
  atoms: Float32Array[];
  /** bond atom-index pairs [a0, b0, a1, b1, ...] per structure */
  bonds: Uint16Array[];
}

export type StructureColumns = Structures;

export type FragmentMechanism =
  | 'none'
  | 'precursor'
  | 'secondary_nl'
  | 'cyclization'
  | 'rearrangement'
  | 'unsat_series'
  | 'h2o_adduct'
  | 'n2_adduct'
  | 'isotope'
  | 'radical'
  | 'inst_bg';

export interface ProductStructures {
  /** canvas size of the product drawings, px */
  size: [number, number];
  smiles: string[];
  labels: string[];
  /** stroked bonds / filled shapes, as SVG path data */
  lines: string[];
  shapes: string[];
}

export interface FragmentAnnotation {
  /** index into peaksOf(db, kind, specIndex).mz */
  peak: number;
  /**
   * 'structure' = direct RDKit parent-graph cleavage match,
   * 'product' = Layer-3 proposed rearrangement/cyclization/adduct 2D product ion,
   * 'formula' = subformula/mechanism match without 2D structure,
   * 'isotope' = M+1/M+2 isotope satellite of another peak,
   * 'artifact' = known instrument background ion (e.g. CrOx-)
   */
  kind: 'structure' | 'product' | 'formula' | 'isotope' | 'artifact';
  /** ion formula (e.g. 'C8H5O3'), no charge sign */
  formula: string;
  /** theoretical ion m/z */
  theoMz: number;
  /** mass error in ppm (obs - theo) / theo * 1e6 */
  ppm: number;
  /** neutral loss in Da (0 for precursor / non-loss mechanisms) */
  nlDa: number;
  /** neutral loss formula ('' for precursor / non-loss mechanisms) */
  nlFormula: string;
  /** heavy-atom indices into structures.atoms[structIdx]; empty unless kind === 'structure' */
  atoms: readonly number[];
  /** alternative matching site count (0 if unique) */
  alternatives: number;
  /** palette color slot 0..7 for top colored structural fragments, or -1 */
  color: number;
  /** mechanistic classification from fragment_explainer.py */
  mech: FragmentMechanism;
  /** true when all alternative sites are symmetry-equivalent molecular copies */
  symmetryOnly: boolean;
  /** 0-based parent peak index in the same spectrum for cascades/isotopes/adducts, or -1 */
  parentPeak: number;
  /** human-readable origin/cascade string (e.g. 'from 233.04 · −H₂O', 'M+1 of 355.07'), or '' */
  cascadeLabel: string;
  /** non-covalent adduct neutral loss (e.g. 'NH3', 'FA', 'ACN+NH3'), or '' */
  adductLoss: string;
  /** index into db.frag.products, or -1 */
  productIndex: number;
  /** concise human-readable Layer-3 product name, or '' */
  productLabel: string;
}

export interface SpectrumExplanation {
  tier: 1 | 2;
  /** total peaks with rel >= 1% considered for coverage KPIs */
  totalPeaks: number;
  explainedPeaks: number;
  /** 0..100 */
  explainedIntensityPct: number;
  /** heavy atoms covered (0 for tier 2) */
  atomsCovered: number;
  totalAtoms: number;
  /** distinct symmetry orbits covered by depth>=1 structural fragments (0 for tier 2) */
  orbitsCovered: number;
  /** total distinct symmetry orbits in the parent structure (0 for tier 2) */
  totalOrbits: number;
  /** intact precursor only; no diagnostic cleavage fragments observed */
  precursorOnly: boolean;
  /** precursor purity < 85% or chimeric co-isolation detected */
  lowPurityOrChimeric: boolean;
  /** Q-TOF ringing satellites were detected/filtered */
  qtofRingingFiltered: boolean;
  /** count of direct structural cleavage fragments (kind === 'structure' && mech !== 'precursor') */
  directCount: number;
  /** count of Layer-3 proposed product ion annotations (kind === 'product') */
  productCount: number;
  /** map-friendly list of annotated peaks, plus O(1) lookup by peak index */
  items: FragmentAnnotation[];
  byPeak: Map<number, FragmentAnnotation>;
}

/** Compact columnar storage for precomputed MS/MS fragment explanations. */
export interface FragBlock {
  formulas: string[];
  atomSets: readonly (readonly number[])[];
  products?: ProductStructures | null;
  tier: Uint8Array;
  total: Uint16Array;
  explained: Uint16Array;
  /** explained intensity % x 10 (0..1000) */
  pct: Uint16Array;
  atomsCov: Uint8Array;
  orbitsCov: Uint8Array;
  orbitsTot: Uint8Array;
  /** bit 0 = precursorOnly, bit 1 = lowPurityOrChimeric, bit 2 = qtofRingingFiltered */
  specFlags: Uint8Array;
  prec: Uint16Array;
  /** monomer precursor formula index into formulas (0 if empty/same as prec) */
  precMono: Uint16Array;
  /** annotation offset per spectrum (length nSpec + nStd + 1) */
  start: Uint32Array;
  peak: Uint16Array;
  formula: Uint16Array;
  atoms: Uint16Array;
  alt: Uint8Array;
  /** packed bits: 0..3 = color+1 (0 => -1), 4..5 = charge-1, 6 = isoPrec */
  meta: Uint8Array;
  /** packed bits: 0..3 = FragmentMechanism index (0..10), bit 4 (0x10) = symmetryOnly */
  mech: Uint8Array;
  /** 0 = none, >0 = 1 + index into products */
  prod: Uint16Array;
  /** 0 = none, >0 = 1 + 0-based parent peak index in same spectrum */
  parent: Uint16Array;
  /** index into formulas for non-covalent adduct loss (0 = '') */
  adductLoss: Uint16Array;
}

export interface CompoundColumns {
  id: string[];
  name: number[];
  short: number[];
  family: number[];
  formula: number[];
  structure: number[];
  cls: number[];
  cat: number[];
  series: number[];
  step: number[];
  keller: number[];
  note: number[];
}

type NumCol = Float64Array;

export interface FeatureColumns {
  id: string[];
  comp: number[];
  pol: Pol[];
  mz: NumCol;
  z: number[];
  adduct: number[];
  /** reference RT (min) */
  rt: NumCol;
  rtB: NumCol;
  rtQ: NumCol;
  rtA: NumCol;
  rtAs: number[];
  rtE: NumCol;
  rtEs: number[];
  /** bit masks over vocab.containers / vocab.instruments */
  cont: number[];
  plat: number[];
  action: number[];
  level: number[];
  /** 0..3 = A..D */
  grade: number[];
  elution: number[];
  source: number[];
  canopus: number[];
  note: number[];
  blank: number[];
  solvent: number[];
  paper: number[];
  conflict: number[];
}

export interface EvidenceColumns {
  feat: number[];
  cont: number[];
  plat: number[];
  fc: NumCol;
  reps: number[];
  grade: number[];
  ms2: number[];
  coverage: number[];
  paper: number[];
}

export interface SpectrumColumns {
  id: string[];
  feat: number[];
  inst: number[];
  acq: number[];
  ce: number[];
  obs: NumCol;
  rtObs: NumCol;
  rt: NumCol;
  tier: number[];
  purity: NumCol;
  snr: NumCol;
  xcos: NumCol;
  core: number[];
  rep: number[];
  conflict: number[];
  n: number[];
}

export interface StandardColumns {
  id: string[];
  inst: number[];
  ce: number[];
  pol: Pol[];
  group: number[];
  n_unit: number[];
  name: number[];
  short: number[];
  formula: number[];
  structure: number[];
  adduct: number[];
  z: number[];
  iso: number[];
  mz: NumCol;
  obs: NumCol;
  rtObs: NumCol;
  rt: NumCol;
  tier: number[];
  purity: NumCol;
  snr: NumCol;
  n: number[];
}

export interface QuarantineRow {
  id: string;
  type: string;
  pol: Pol;
  mz: number;
  rt: number;
  name: string;
  adduct: string;
  reason: string;
}

export interface RtAnchor {
  name: string;
  pol: Pol;
  adduct: string;
  mz: number;
  rt: number;
  default: boolean;
}

export interface RtMap {
  from: number[];
  to: number[];
}

export interface Db {
  version: string;
  counts: Record<string, number>;
  vocab: Vocab;
  strings: string[];
  structures: Structures;
  comp: CompoundColumns;
  feat: FeatureColumns;
  evid: EvidenceColumns;
  spec: SpectrumColumns;
  std: StandardColumns;
  /** peaks of all spectra, then of all standards */
  peakMz: Float64Array;
  peakInt: Float64Array;
  /** peak offset per spectrum (length nSpec + nStd + 1) */
  peakStart: Uint32Array;
  /** first spectrum / evidence row per feature (length nFeat + 1) */
  specStart: Uint32Array;
  evidStart: Uint32Array;
  /** features of each compound: compFeat[compStart[c] .. compStart[c + 1]] */
  compStart: Uint32Array;
  compFeat: Uint32Array;
  /** precomputed Tier 1 & Tier 2 MS/MS fragment explanations */
  frag: FragBlock | null;
  quarantine: QuarantineRow[];
  rtAnchors: RtAnchor[];
  rtMaps: Record<string, RtMap>;
}

export interface Peaks {
  mz: Float64Array;
  int: Float64Array;
}

/** Indices of vocab.actions. Fixed by the bundle builder. */
export const ACTION = { exogenous: 0, unannotated: 1, solvent: 2, lipid: 3 } as const;

/** Index of the "MS1 only" grade. */
export const GRADE_D = 3;

/* ------------------------------------------------------------------ search */

export interface QuerySpectrum {
  title: string;
  /** precursor m/z */
  mz: number;
  pol: Pol | null;
  /** RT in minutes, or null */
  rt: number | null;
  peaks: Peaks;
  /** link to a table row (FEATURE_ID / SCANS), if any */
  key?: string;
}

export interface SearchOptions {
  /** precursor tolerance, ppm */
  ppm: number;
  /** fragment tolerance, Da */
  tol: number;
  /** lowest fragment m/z used: 50 = same platform, 85 = cross-platform */
  minMz: 50 | 85;
  scope: 'core' | 'extended';
  /** RT window (min), or null = ignore RT */
  rtTol: number | null;
  /** polarity for spectra that do not state one */
  pol: Pol;
}

export interface SpectrumHit {
  kind: 'db' | 'std';
  /** index into db.spec or db.std */
  index: number;
  /** feature index, -1 for standards */
  feat: number;
  ppm: number;
  dRt: number | null;
  cosine: number;
  entropy: number;
  matched: number;
}

export type Verdict = 'remove' | 'flag' | 'review' | 'keep';

export interface QueryResult {
  verdict: Verdict;
  /** best spectrum per entry, best first */
  hits: SpectrumHit[];
  /** entries inside the precursor window */
  candidates: number;
  /** query fragments left after filtering */
  usable: number;
  /** hit that decided the verdict (index into hits), -1 if none */
  decisive: number;
}

/* --------------------------------------------------------------- screening */

export interface ColumnMap {
  mz: number;
  rt: number;
  ms2: number;
  name: number;
  adduct: number;
  id: number;
}

export type RtUnit = 'min' | 's';

export interface TableInfo {
  id: number;
  fileName: string;
  format: string;
  delimiter: string;
  rows: number;
  columns: string[];
  guess: ColumnMap;
  /** unit of the guessed RT column */
  rtUnit: RtUnit;
  /** the unit each column would have as RT */
  units: RtUnit[];
  pol: Pol | null;
  mixed: boolean;
}

export type RtMode = 'ignore' | 'same' | 'calibrate';

export interface AnchorPick {
  /** index into db.rtAnchors */
  anchor: number;
  /** RT in the user's table (min) */
  rt: number;
}

export interface ScreenOptions {
  columns: ColumnMap;
  rtUnit: RtUnit;
  pol: Pol;
  ppm: number;
  rtMode: RtMode;
  rtTol: number;
  anchors: AnchorPick[];
  /** bit mask over vocab.containers; 0 = all */
  containers: number;
  /** true: only MS/MS matches may be removed */
  strict: boolean;
}

/** Strength of the best match. */
export const EVIDENCE = { none: 0, mz: 1, mzRt: 2, msms: 3 } as const;

/** Why a row got its verdict. Order matches REASON_TEXT in lib/labels.ts */
export const REASON = {
  none: 0,
  msms: 1,
  mzRt: 2,
  lipid: 3,
  mzOnly: 4,
  noEntryMsms: 5,
  named: 6,
  msmsDisagrees: 7,
  rtDiffers: 8,
  strict: 9,
  noMz: 10,
  otherPol: 11,
} as const;

export interface ScreenResult {
  rows: number;
  verdict: Uint8Array;
  evidence: Uint8Array;
  reason: Uint8Array;
  /** best feature index, -1 = none */
  feat: Int32Array;
  mz: Float64Array;
  /** RT as given, min */
  rt: Float64Array;
  /** RT on the reference scale, min */
  rtRef: Float64Array;
  ppm: Float32Array;
  dRt: Float32Array;
  cosine: Float32Array;
  candidates: Uint16Array;
  label: string[];
  name: string[];
  /** rows with a usable MS/MS spectrum */
  withMs2: number;
  /** ions of the other polarity, not compared */
  otherPol: number;
  /** m/z + RT matches (without MS/MS proof), and how many are expected by chance */
  unproven: number;
  chance: number;
  ms: number;
}

export const VERDICTS: Verdict[] = ['keep', 'review', 'flag', 'remove'];
