import type { IconName } from '../components/Icon';
import type { Verdict } from '../engine/types';

/** Every term shown in the app is defined here once. */

export const CONTAINERS: Record<string, { label: string; letter: string }> = {
  Eppendorf: { label: 'Eppendorf', letter: 'E' },
  Fisher: { label: 'Fisherbrand', letter: 'F' },
  Axygen: { label: 'Axygen', letter: 'A' },
  Corning: { label: 'Corning Glass', letter: 'C' },
};

export const INSTRUMENTS: Record<string, string> = {
  Bruker_maXisII: 'Bruker maXis II',
  Thermo_QExactive_HF: 'Q Exactive HF',
  Agilent_6546_QTOF: 'Agilent 6546',
  Thermo_Exploris240: 'Exploris 240',
};

export type Tone = 'accent' | 'amber' | 'teal' | 'slate' | 'plain';

/** What an entry is, and what to do about it. Index = vocab.actions */
export const TYPES: { label: string; color: string; advice: string; help: string }[] = [
  {
    label: 'Contaminant',
    color: '--c-contaminant',
    advice: 'Confirmed contaminant. Remove if MS/MS matches.',
    help: 'Known compound from containers. Not a natural lipid.',
  },
  {
    label: 'Unconfirmed',
    color: '--c-unannotated',
    advice: 'Leaches from empty containers. Remove if MS/MS matches.',
    help: 'Found in empty containers. Identity not confirmed.',
  },
  {
    label: 'Solvent',
    color: '--c-solvent',
    advice: 'Solvent background. Remove if MS/MS matches.',
    help: 'Also present in the solvent blank.',
  },
  {
    label: 'Lipid look-alike',
    color: '--c-lipid',
    advice: 'Also a natural lipid. Keep & flag.',
    help: 'Released by containers, but also a natural lipid. Never delete it automatically.',
  },
];

/** Advice for entries without MS/MS, whatever their type. Table Screening says the same. */
export const MS1_ADVICE = 'MS1 only, not enough to remove.';

/** Order in which types are listed */
export const TYPE_ORDER = [0, 3, 2, 1];

/** Annotation confidence. Index = vocab.levels */
export const LEVELS: { label: string; help: string }[] = [
  { label: 'Level 1', help: 'Confirmed with a standard' },
  { label: 'Level 2a', help: 'Matches a library spectrum' },
  { label: 'Level 2b', help: 'Probable structure' },
  { label: 'Level 3', help: 'Compound family' },
  { label: 'Level 4', help: 'Formula only' },
  { label: 'Level 5', help: 'Exact mass only' },
  { label: 'Unresolved', help: 'Published name disproved by a standard' },
];

export const GRADES: { label: string; help: string }[] = [
  { label: 'A', help: 'Clean MS/MS on 2 or more platforms' },
  { label: 'B', help: 'Clean MS/MS on 1 platform' },
  { label: 'C', help: 'MS/MS with limits' },
  { label: 'D', help: 'MS1 only' },
];

export const TIERS: Record<string, string> = {
  A_High: 'High quality',
  B1_Chimeric: 'Mixed precursor',
  B2_LowFrag: 'Few fragments',
  B3_UnverifiedPurity_2023CSV: 'Purity not checked',
  B4_OffRT: 'RT off',
  B5_SinglePlat_Gt1000Da: 'One platform, > 1000 Da',
  C_LowSignal: 'Low signal',
};

export const ELUTION = ['Peak', 'Continuous bleed'];

/** The first list of contaminants, and the LC method that the reference RT belongs to */
export const PAPER = 'Canez & Li 2024';
export const PAPER_SOURCE = 'Canez & Li, Anal. Chem. 2024, 96, 3544';
/** P0072 -> No. 72 (Table S7, plastic), G0001 -> No. 753 (Table S12, glass: starts with 753), S22_FA16_0 -> Table S22 */
export const paperNumber = (code: string) =>
  /^S\d/.test(code)
    ? `Table ${code.split('_')[0]}`
    : `No. ${code.split(';').map((c) => Number(c.slice(1)) + (c[0] === 'G' ? 752 : 0)).join(', ')}`;

/** Blank evidence without a fold change. Index = vocab.coverage */
export const BLANKS: Record<string, string> = {
  SinglePlat_SameDayBlk: 'Same-day blank',
  Strong_MultiPlat_SameDayBlk: 'Same-day blank',
  Paper_UBQ_Curated: PAPER,
  Corning_2023_UBQ_3of3_paper: PAPER,
  Corning_2023_Raw_Rescued: '2023 raw data',
};

/** Where an annotation comes from. The first pattern that fits wins; everything else was assigned by hand. */
const SOURCES: [RegExp, string][] = [
  [/^(Unannotated)?$/, ''],
  [/AuthenticStd|StdMS1RT/, 'Standard'],
  [/MassBank/, 'MassBank'],
  [/GNPS/, 'GNPS'],
  [/OpenSpectralLib/, 'Open spectral library'],
  [/InternalMS2Propagation/, 'Library spectrum match'],
  [/^Paper/, PAPER],
  [/LMSD/, 'LIPID MAPS'],
  [/msbuddy/, 'msbuddy'],
  [/manual.*sirius|sirius.*manual/i, 'SIRIUS, manual review'],
  [/sirius/i, 'SIRIUS'],
  [/Engine/, 'Formula tool'],
  [/^/, 'Manual review'],
];
/** '' = not annotated */
export const sourceLabel = (code: string) => SOURCES.find(([re]) => re.test(code))![1];

/** Repeating unit of a homologue series: always the formula, not the name of the polymer */
const UNITS: Record<string, string> = { PPG: 'C3H6O', PEG: 'C2H4O', PDMS: 'C2H6OSi', Me2SiO: 'C2H6OSi' };
/** "PPG(58.04186)" -> "C3H6O" */
export const unitLabel = (step: string) => {
  const unit = step.replace(/\(.*/, '');
  return UNITS[unit] ?? unit;
};

/** CID40 -> CID 40, sHCD30-40-50 -> HCD 30/40/50 */
export const energyLabel = (e: string) => e.replace(/^s?(CID|HCD)/, '$1 ').replace(/-/g, '/');

export const VERDICT: Record<Verdict, { label: string; icon: IconName; tone: Tone; color: string; help: string }> = {
  remove: {
    label: 'Remove',
    icon: 'remove',
    tone: 'accent',
    color: '--c-contaminant',
    help: 'Matches a container contaminant.',
  },
  flag: {
    label: 'Keep & flag',
    icon: 'flag',
    tone: 'amber',
    color: '--c-lipid',
    help: 'Also a natural lipid. Keep it, but do not trust its amount.',
  },
  review: {
    label: 'Review',
    icon: 'eye',
    tone: 'slate',
    color: '--c-review',
    help: 'Not enough evidence. Decide yourself.',
  },
  keep: { label: 'Keep', icon: 'check', tone: 'plain', color: '--c-unannotated', help: 'No match.' },
};

/** Index = REASON */
export const REASON_TEXT = [
  '',
  'MS/MS matches',
  'm/z and RT match',
  'Also a natural lipid',
  'Only m/z matches',
  'Entry has no usable MS/MS',
  'Already named in your table',
  'MS/MS does not match',
  'MS/MS matches, RT differs',
  'No MS/MS proof',
  'No valid m/z',
  'Other polarity',
];
