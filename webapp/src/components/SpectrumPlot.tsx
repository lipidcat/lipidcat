import { useEffect, useLayoutEffect, useMemo, useRef, useState, type PointerEvent, type ReactNode } from 'react';
import { createPortal } from 'react-dom';
import type { Db, FragmentAnnotation, FragmentMechanism, Peaks, Pol, SpectrumExplanation } from '../engine/types';
import { useDbState } from '../lib/db';
import type { Compared } from '../lib/features';
import { fixed, formulaParts, signed } from '../lib/format';
import { ticks } from '../lib/scale';
import { Formula } from './FeatureParts';
import { ProductStructure, Structure } from './Structure';
import { cx, IconButton, useWidth } from './ui';

export const FRAGMENT_COLORS = [
  '#3b82f6',
  '#ec4899',
  '#10b981',
  '#f59e0b',
  '#8b5cf6',
  '#06b6d4',
  '#ef4444',
  '#84cc16',
] as const;

export function fragmentColor(slot: number): string | null {
  return slot >= 0 && slot < FRAGMENT_COLORS.length ? FRAGMENT_COLORS[slot] : null;
}

export type PeakCategory = 'structure' | 'product' | 'formula' | 'isotope';

export function annotationColor(ann: FragmentAnnotation): string {
  if (ann.kind === 'structure') return fragmentColor(ann.color) ?? 'var(--accent)';
  if (ann.kind === 'product') return 'var(--frag-product)';
  if (ann.kind === 'isotope' || ann.kind === 'artifact') return 'var(--muted)';
  return 'var(--frag-formula)';
}

function categoryOf(ann: FragmentAnnotation): PeakCategory {
  if (ann.kind === 'structure') return 'structure';
  if (ann.kind === 'product') return 'product';
  if (ann.kind === 'isotope' || ann.kind === 'artifact') return 'isotope';
  return 'formula';
}

export function ionChargeSign(ann: FragmentAnnotation, polarity: Pol): string {
  const base = polarity === 1 ? '−' : '+';
  const isRadical =
    ann.mech === 'radical' ||
    (ann.mech === 'inst_bg' && (ann.formula === 'CrO3' || ann.formula === 'CrO4')) ||
    ann.productLabel.includes('•');
  return isRadical ? `•${base}` : base;
}

type MechTone = 'default' | 'product' | 'adduct' | 'muted';

const MECH_BADGE: Record<FragmentMechanism, { label: string; tone: MechTone } | null> = {
  none: null,
  precursor: null,
  secondary_nl: { label: 'Secondary loss', tone: 'default' },
  cyclization: { label: 'Ring contraction / cyclization', tone: 'product' },
  rearrangement: { label: 'Rearrangement', tone: 'product' },
  unsat_series: { label: 'Unsaturated chain series', tone: 'default' },
  h2o_adduct: { label: 'Trap +H₂O adduct', tone: 'adduct' },
  n2_adduct: { label: 'HCD +N₂ adduct', tone: 'adduct' },
  isotope: { label: 'Isotope satellite', tone: 'muted' },
  radical: { label: 'Odd-electron radical', tone: 'default' },
  inst_bg: { label: 'Instrument background', tone: 'muted' },
};

function mechanismBadge(ann: FragmentAnnotation, structure: number): { label: string; tone: MechTone } | null {
  const mapped = MECH_BADGE[ann.mech];
  if (mapped) {
    if (ann.kind === 'product' && mapped.tone === 'default') {
      return { label: mapped.label, tone: 'product' };
    }
    return mapped;
  }
  if (ann.kind === 'isotope') return { label: 'Isotope satellite', tone: 'muted' };
  if (ann.kind === 'artifact') return { label: 'Instrument background', tone: 'muted' };
  if (ann.kind === 'product') return { label: 'Rearrangement', tone: 'product' };
  if (ann.kind === 'formula' && structure >= 0) return { label: 'Formula match', tone: 'default' };
  return null;
}

function hasProductStructure(ann: FragmentAnnotation, db: Db | null): boolean {
  const products = db?.frag?.products;
  return Boolean(
    ann.kind === 'product' &&
      ann.productIndex >= 0 &&
      products &&
      ann.productIndex < products.lines.length,
  );
}

function hasMiniStructure(ann: FragmentAnnotation | null, structure: number, db: Db | null): boolean {
  if (!ann || !db) return false;
  if (ann.kind === 'structure' && ann.atoms.length > 0 && structure >= 0) return true;
  return hasProductStructure(ann, db);
}

/** Render an adduct neutral loss string (e.g. "NH3", "FA", "ACN+NH3") with typographic subscripts. */
function formatAdductLoss(loss: string): ReactNode {
  const parts = loss.split('+').filter(Boolean);
  return parts.map((part, idx) => (
    <span key={idx} className="formula">
      {idx > 0 && ' − '}
      {formulaParts(part).map((p, i) => (/^\d/.test(p) ? <sub key={i}>{p}</sub> : p))}
    </span>
  ));
}

export interface Side {
  peaks: Peaks;
  label?: string;
  compared?: Compared;
}

interface Hover {
  side: 'top' | 'bottom';
  i: number;
}

interface PeakLabel {
  i: number;
  x: number;
  y?: number;
  formula?: string;
  charge?: string;
  box?: LabelBox;
  textW?: number;
  stemX?: number;
  stemY0?: number;
  stemY1?: number;
}

interface LabelBox {
  x0: number;
  x1: number;
  y0: number;
  y1: number;
}

interface StickFilterState {
  dimClass: boolean;
  opacity?: number;
}

const NO_FILTER: StickFilterState = { dimClass: false };

function boxesOverlap(a: LabelBox, b: LabelBox): boolean {
  return !(a.x1 <= b.x0 || b.x1 <= a.x0 || a.y1 <= b.y0 || b.y1 <= a.y0);
}

/** Extract concise delta label for a cascade arc apex pill (e.g. "+N₂", "+H₂O", "M+1", "−H₂O"). */
function cascadeArcLabel(ann: FragmentAnnotation): string {
  if (ann.mech === 'n2_adduct') return '+N₂';
  if (ann.mech === 'h2o_adduct') return '+H₂O';
  if (ann.mech === 'isotope') {
    const m = ann.cascadeLabel.match(/^M\+\d+/);
    return m ? m[0] : 'M+1';
  }
  const dotIdx = ann.cascadeLabel.indexOf('·');
  if (dotIdx >= 0) {
    const part = ann.cascadeLabel.slice(dotIdx + 1).trim();
    if (part) return part;
  }
  return ann.cascadeLabel || '';
}

function cascadeArcTone(ann: FragmentAnnotation): MechTone {
  if (ann.mech === 'isotope') return 'muted';
  if (ann.mech === 'h2o_adduct' || ann.mech === 'n2_adduct') return 'adduct';
  if (ann.kind === 'product') return 'product';
  return 'default';
}

// two rows above the plot (titles, peak labels), one or two below (peak labels, axis)
const M = { left: 40, right: 12, top: 20, bottom: 24 };
const LABEL = 16;

/** The precursor and low fragments are not compared. */
const status = (s: Side, mz: number) =>
  s.compared?.matched.has(mz) ? 'Matched' : s.compared?.used.has(mz) ? 'Not matched' : 'Not compared';

/** SVG <tspan> sequence for a charged ion formula with true typographic subscripts. */
function svgFormula(formula: string, charge: string): ReactNode {
  if (!formula) return null;
  const segs: { text: string; kind: 'base' | 'sub' | 'sup' }[] = formulaParts(formula).map((p) => ({
    text: p,
    kind: /^\d/.test(p) ? 'sub' : 'base',
  }));
  segs.push({ text: charge, kind: 'sup' });
  const offset = { base: 0, sub: 2.2, sup: -3.0 } as const;
  let prev = 0;
  return segs.map((s, i) => {
    const dy = offset[s.kind] - prev;
    prev = offset[s.kind];
    return (
      <tspan
        key={i}
        dy={dy !== 0 ? dy : undefined}
        fontSize={s.kind === 'sub' ? '0.74em' : s.kind === 'sup' ? '0.78em' : undefined}
      >
        {s.text}
      </tspan>
    );
  });
}

/** Conservative rendered SVG text width (px) of a charged formula label (11px weight 500 + 3px halo). */
function estimateFormulaTextWidth(formula: string, chargeLen = 1): number {
  let w = (chargeLen > 1 ? 10.5 : 6.5) + 4; // superscript charge sign + stroke halo
  for (let i = 0; i < formula.length; i++) {
    const c = formula.charCodeAt(i);
    if (c >= 48 && c <= 57) w += 5.3; // subscript digit (0.74em)
    else if (c === 105 || c === 108) w += 3.8; // narrow lowercase (i, l)
    else if (c >= 97 && c <= 122) w += 5.6; // lowercase element letter (e.g. a, r, n)
    else if (c === 77 || c === 87) w += 9.0; // wide uppercase (M, W)
    else w += 8.0; // standard uppercase element letter
  }
  return Math.max(28, w);
}

/** Fragment spectrum; with `bottom` a mirror plot. Drag to zoom, double-click to reset. */
export function SpectrumPlot({
  top,
  bottom,
  precursor,
  height = bottom ? 320 : 240,
  explanation = null,
  db,
  structure = -1,
  structureTitle = '',
  polarity = 0,
  adduct,
  focusedPeak = null,
  categoryFilter = null,
  onHoverPeak,
  onSelectPeak,
}: {
  top: Side;
  bottom?: Side;
  precursor: number;
  height?: number;
  explanation?: SpectrumExplanation | null;
  db?: Db;
  structure?: number;
  structureTitle?: string;
  polarity?: Pol;
  adduct?: string;
  focusedPeak?: number | null;
  categoryFilter?: PeakCategory | null;
  onHoverPeak?: (peakIdx: number | null) => void;
  onSelectPeak?: (peakIdx: number | null) => void;
}) {
  const { db: ctxDb } = useDbState();
  const resolvedDb = db ?? ctxDb;
  const [ref, width] = useWidth<HTMLDivElement>();
  const [zoom, setZoom] = useState<[number, number] | null>(null);
  const [showFullRange, setShowFullRange] = useState(false);
  const [drag, setDrag] = useState<[number, number] | null>(null);
  const [hover, setHover] = useState<Hover | null>(null);
  const start = useRef<number | null>(null);
  const lastHover = useRef<number | null>(null);
  const onHoverRef = useRef(onHoverPeak);
  onHoverRef.current = onHoverPeak;

  const explainMode = Boolean(explanation && !bottom);
  const activeCategory: PeakCategory | null = explainMode ? categoryFilter : null;
  const chargeSign = polarity === 1 ? '−' : '+';

  const setHoverSynced = (next: Hover | null) => {
    setHover((prev) => (prev?.side === next?.side && prev?.i === next?.i ? prev : next));
    const nextIdx = next && next.side === 'top' ? next.i : null;
    if (nextIdx !== lastHover.current) {
      lastHover.current = nextIdx;
      onHoverRef.current?.(nextIdx);
    }
  };

  useEffect(() => {
    setShowFullRange(false);
    setZoom(null);
  }, [top.peaks.mz.buffer, top.peaks.mz.byteOffset, top.peaks.mz.length]);

  useEffect(() => {
    setHover(null);
    if (lastHover.current !== null) {
      lastHover.current = null;
      onHoverRef.current?.(null);
    }
  }, [top.peaks.mz.buffer, top.peaks.mz.byteOffset, top.peaks.mz.length, explanation]);

  const full = useMemo<[number, number]>(() => {
    const all = [top.peaks.mz, bottom?.peaks.mz].flatMap((m) => (m?.length ? [m[0], m[m.length - 1]] : []));
    const lo = Math.min(...all, precursor);
    const hi = Math.max(...all, precursor);
    const pad = Math.max(8, (hi - lo) * 0.04);
    return [Math.max(0, lo - pad), hi + pad];
  }, [top.peaks, bottom?.peaks, precursor]);

  /** Smart default x-range on fragment-only single spectra (never alters mirror plots). */
  const smartDomain = useMemo<[number, number] | null>(() => {
    if (bottom || !Number.isFinite(precursor) || precursor <= 0) return null;
    const mz = top.peaks.mz;
    if (mz.length < 3) return null;
    let minMz = Infinity;
    let maxMz = -Infinity;
    for (let i = 0; i < mz.length; i++) {
      const v = mz[i];
      if (v < minMz) minMz = v;
      if (v > maxMz) maxMz = v;
    }
    if (!Number.isFinite(minMz) || !Number.isFinite(maxMz) || maxMz >= precursor * 0.72) return null;
    const pad = Math.max(25, (maxMz - minMz) * 0.08);
    const hi = maxMz + pad;
    if (hi >= precursor - 5) return null;
    return [Math.max(0, minMz - pad), hi];
  }, [bottom, top.peaks, precursor]);

  const defaultDomain = smartDomain && !showFullRange ? smartDomain : full;
  const [x0, x1] = zoom ?? defaultDomain;
  const showPrecPill = Boolean(smartDomain && !zoom);
  const w = Math.max(10, width - M.left - M.right);
  const h = height - M.top - M.bottom;
  const base = bottom ? M.top + h / 2 : M.top + h;
  const reach = (bottom ? h / 2 : h) - LABEL;
  const px = (mz: number) => M.left + ((mz - x0) / (x1 - x0)) * w;
  /** centre of a peak label, kept strictly inside the plot bounds */
  const clampLabelX = (rawX: number, halfW = 24) => {
    const lo = M.left + halfW;
    const hi = M.left + w - halfW;
    return lo > hi ? M.left + w / 2 : Math.min(Math.max(rawX, lo), hi);
  };
  const labelX = (mz: number, halfW = 24) => clampLabelX(px(mz), halfW);
  const parent = precursor >= x0 && precursor <= x1 ? px(precursor) : null;
  const toMz = (x: number) => x0 + ((x - M.left) / w) * (x1 - x0);
  const axis = ticks(x0, x1, Math.max(3, Math.floor(w / 90)));

  const sides = [
    { key: 'top' as const, side: top, dir: -1 },
    ...(bottom ? [{ key: 'bottom' as const, side: bottom, dir: 1 }] : []),
  ].map((s) => {
    const { mz, int } = s.side.peaks;
    let max = 0;
    for (const v of int) if (v > max) max = v;
    const y = (i: number) => base + s.dir * (int[i] / (max || 1)) * reach;
    const visible: number[] = [];
    for (let i = 0; i < mz.length; i++) if (mz[i] >= x0 && mz[i] <= x1) visible.push(i);

    const isExplainedTop = explainMode && s.key === 'top' && explanation !== null;
    const paths = { on: '', off: '', structure: '', formula: '', product: '', muted: '' };
    const colored: string[] = isExplainedTop ? new Array<string>(FRAGMENT_COLORS.length).fill('') : [];

    if (isExplainedTop && explanation) {
      for (const i of visible) {
        const xPos = px(mz[i]);
        const yPos = y(i);
        const seg = `M${xPos.toFixed(1)} ${base}V${yPos.toFixed(1)}`;
        const ann = explanation.byPeak.get(i);
        if (!ann) {
          paths.off += seg;
        } else if (ann.kind === 'structure') {
          if (ann.color >= 0 && ann.color < FRAGMENT_COLORS.length) colored[ann.color] += seg;
          else paths.structure += seg;
        } else if (ann.kind === 'product') {
          paths.product += seg;
        } else if (ann.kind === 'isotope' || ann.kind === 'artifact') {
          paths.muted += seg;
        } else {
          paths.formula += seg;
        }
      }
    } else {
      for (const i of visible) {
        const on = !bottom || s.side.compared?.matched.has(mz[i]);
        paths[on ? 'on' : 'off'] += `M${px(mz[i]).toFixed(1)} ${base}V${y(i).toFixed(1)}`;
      }
    }

    // label the strongest peaks that have room: strict 2D bbox non-overlap in explain mode
    const labels: PeakLabel[] = [];
    const maxLabels = width < 480 ? 4 : 8;
    if (isExplainedTop && explanation) {
      const rankKind = (ann: FragmentAnnotation) =>
        ann.kind === 'structure' && ann.color >= 0 ? 3 : ann.kind === 'product' ? 2 : ann.kind === 'structure' ? 1 : 0;
      const candidates = visible
        .filter((i) => {
          const ann = explanation.byPeak.get(i);
          return ann !== undefined && ann.kind !== 'isotope' && ann.kind !== 'artifact';
        })
        .sort((a, b) => {
          const diff = int[b] - int[a];
          if (diff !== 0) return diff;
          return rankKind(explanation.byPeak.get(b)!) - rankKind(explanation.byPeak.get(a)!);
        });

      const minLabelY = M.top + 10; // clears plot-title (0..16) and Precursor tick (y=11)
      const padX = 6; // horizontal breathing room on each side of text halo
      const topPad = 13; // baseline to top of superscript + halo + air gap
      const botPad = 6; // baseline to bottom of subscript + halo + air gap
      const placed: {
        i: number;
        x: number;
        y: number;
        box: LabelBox;
        textW: number;
        formula: string;
        charge: string;
        stemX?: number;
        stemY0?: number;
        stemY1?: number;
      }[] = [];

      const stemClear = (cx: number, ly: number, textHalfW: number, skipIdx: number) =>
        visible.every((k) => k === skipIdx || Math.abs(px(mz[k]) - cx) > textHalfW + 3 || y(k) > ly + botPad);
      const leaderClear = (px0: number, sy: number, cx: number, ly: number) => {
        const ly0 = ly + 5;
        if (sy <= ly0) return true;
        const leaderBox: LabelBox = {
          x0: Math.min(px0, cx) - 1.5,
          x1: Math.max(px0, cx) + 1.5,
          y0: ly0,
          y1: sy,
        };
        return placed.every((p) => !boxesOverlap(leaderBox, p.box));
      };

      for (const i of candidates) {
        if (placed.length >= maxLabels || int[i] < 0.03 * max) break;
        const ann = explanation.byPeak.get(i)!;
        const formula = ann.formula;
        const charge = ionChargeSign(ann, polarity);
        const textW = estimateFormulaTextWidth(formula, charge.length);
        const textHalfW = textW / 2;
        const halfW = textHalfW + padX;
        const px0 = px(mz[i]);
        const tipY = y(i);
        const baseY = tipY - 6;
        const maxNudge = Math.min(14, textHalfW * 0.38);
        const dxOpts = [0];
        if (maxNudge >= 6) dxOpts.push(-7, 7);
        if (maxNudge >= 11) dxOpts.push(-maxNudge, maxNudge);

        let inserted = false;
        for (const dy of [0, -7, -16, -24]) {
          const ly = baseY + dy;
          if (ly < minLabelY) continue;
          for (const dx of dxOpts) {
            const cx = clampLabelX(px0 + dx, halfW);
            // Keep clear of the top-right Precursor / Fit-fragments pill when displayed
            if (showPrecPill && cx + halfW > M.left + w - 140 && ly < M.top + 22) continue;
            const box: LabelBox = { x0: cx - halfW, x1: cx + halfW, y0: ly - topPad, y1: ly + botPad };
            if (placed.some((p) => boxesOverlap(box, p.box))) continue;
            if (!stemClear(cx, ly, textHalfW, i)) continue;
            const lifted = tipY - ly > 10;
            if (lifted && !leaderClear(px0, tipY - 3, cx, ly)) continue;
            placed.push({
              i,
              x: cx,
              y: ly,
              box,
              textW,
              formula,
              charge,
              ...(lifted ? { stemX: px0, stemY0: tipY - 3, stemY1: ly + 5 } : {}),
            });
            inserted = true;
            break;
          }
          if (inserted) break;
        }
      }

      for (const p of placed) {
        labels.push({
          i: p.i,
          x: p.x,
          y: p.y,
          formula: p.formula,
          charge: p.charge,
          box: p.box,
          textW: p.textW,
          stemX: p.stemX,
          stemY0: p.stemY0,
          stemY1: p.stemY1,
        });
      }
    } else {
      for (const i of [...visible].sort((a, b) => int[b] - int[a])) {
        if (labels.length >= maxLabels || int[i] < 0.04 * max) break;
        const x = labelX(mz[i]);
        if (
          labels.every((k) => Math.abs(k.x - x) > 58) &&
          visible.every((k) => Math.abs(px(mz[k]) - x) > 25 || ((int[k] - int[i]) / (max || 1)) * reach < 4)
        ) {
          labels.push({ i, x });
        }
      }
    }

    return { ...s, max: max || 1, y, visible, paths, colored, labels, isExplainedTop };
  });

  const pick = (x: number, y: number): Hover | null => {
    const s = sides.length > 1 && y > base ? sides[1] : sides[0];
    let best = -1;
    let dist = 14;
    for (const i of s.visible) {
      const d = Math.abs(px(s.side.peaks.mz[i]) - x);
      if (d < dist || (d === dist && best >= 0 && s.side.peaks.int[i] > s.side.peaks.int[best])) {
        best = i;
        dist = d;
      }
    }
    return best < 0 ? null : { side: s.key, i: best };
  };

  const at = (e: PointerEvent): [number, number] => {
    const r = ref.current!.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  };
  const clamp = (x: number) => Math.min(Math.max(x, M.left), M.left + w);

  const active = hover && sides.find((s) => s.key === hover.side);
  const tip = active && hover.i < active.side.peaks.mz.length ? { x: px(active.side.peaks.mz[hover.i]), y: active.y(hover.i) } : null;

  const topSide = sides[0];
  const hoveredAnn: FragmentAnnotation | null =
    explainMode && explanation && hover && hover.side === 'top' ? (explanation.byPeak.get(hover.i) ?? null) : null;
  const activePeakColor = hoveredAnn ? annotationColor(hoveredAnn) : null;

  const activePeak: number | null = explainMode ? (hover?.side === 'top' ? hover.i : focusedPeak) : null;
  const activeAnn: FragmentAnnotation | null =
    explainMode && explanation && activePeak !== null ? (explanation.byPeak.get(activePeak) ?? null) : null;

  let pinnedInfo: { x: number; y: number; color: string } | null = null;
  if (explainMode && explanation && focusedPeak !== null && focusedPeak >= 0 && focusedPeak < topSide.side.peaks.mz.length) {
    const mz = topSide.side.peaks.mz[focusedPeak];
    if (mz >= x0 && mz <= x1) {
      const ann = explanation.byPeak.get(focusedPeak);
      pinnedInfo = {
        x: px(mz),
        y: topSide.y(focusedPeak),
        color: ann ? annotationColor(ann) : 'var(--ink)',
      };
    }
  }

  // Cascade arc (parentPeak -> activePeak) when both lie within the visible x-domain
  let cascade: {
    parentPeak: number;
    parentColor: string;
    xP: number;
    yP: number;
    xC: number;
    dirX: 1 | -1;
    nudgeParentLabel: boolean;
    sx: number;
    sy: number;
    arcPath: string;
    arrowPath: string;
    label: string;
    tone: MechTone;
    pillX: number;
    pillY: number;
    pillW: number;
    pillH: number;
    pillBox: LabelBox;
    arrowBox: LabelBox;
  } | null = null;

  if (
    explainMode &&
    explanation &&
    activePeak !== null &&
    activeAnn &&
    activeAnn.parentPeak >= 0 &&
    activeAnn.parentPeak < topSide.side.peaks.mz.length &&
    activeAnn.parentPeak !== activePeak &&
    activePeak < topSide.side.peaks.mz.length
  ) {
    const pIdx = activeAnn.parentPeak;
    const pMz = topSide.side.peaks.mz[pIdx];
    const cMz = topSide.side.peaks.mz[activePeak];
    if (pMz >= x0 && pMz <= x1 && cMz >= x0 && cMz <= x1) {
      const xP = px(pMz);
      const yP = topSide.y(pIdx);
      const xC = px(cMz);
      const yC = topSide.y(activePeak);
      const dirX: 1 | -1 = xC >= xP ? 1 : -1;
      const dist = Math.abs(xC - xP);
      const steepDown = yC > yP + 28;

      // Launch cleanly from the rim of the parent peak tip ring, below any parent formula label
      const sx = xP + dirX * 4.2;
      const sy = Math.min(base - 4, yP + (steepDown ? 1.5 : 0));
      const ex = steepDown ? xC : xC - dirX * (dist > 18 ? 2.2 : 0);
      const ey = Math.max(M.top + 4, yC - 5.5);

      let qx: number;
      let qy: number;
      if (steepDown) {
        // Sweep horizontally outward & cleanly BELOW tall parent peak labels (e.g. D16 355.07 -> 373.08)
        qx = dist < 44 ? ex + dirX * Math.max(12, 18 - dist * 0.2) : (sx + ex) / 2 + dirX * 14;
        qy = Math.max(yP + 2, Math.min(ey - 16, yP + Math.max(18, Math.min(32, (yC - yP) * 0.22))));
      } else {
        const topY = Math.min(sy, ey);
        const lift = Math.min(48, Math.max(24, dist * 0.32 + 18));
        qy = Math.max(M.top - 8, topY - lift);
        const dyAbs = Math.abs(ey - sy);
        const bowDir = dyAbs > 24 ? (yC >= yP ? dirX : -dirX) : dirX;
        const bow = dist < 28 ? bowDir * (14 - dist * 0.35) : 0;
        qx = (sx + ex) / 2 + bow;
      }

      const tx = ex - qx;
      const ty = ey - qy;
      const tLen = Math.hypot(tx, ty) || 1;
      const ux = tx / tLen;
      const uy = ty / tLen;
      const nx = -uy;
      const ny = ux;
      const ahLen = 6;
      const ahW = 2.8;
      const bx = ex - ux * ahLen;
      const by = ey - uy * ahLen;
      const lineEx = ex - ux * 2;
      const lineEy = ey - uy * 2;
      const arcPath = `M${sx.toFixed(1)} ${sy.toFixed(1)}Q${qx.toFixed(1)} ${qy.toFixed(1)} ${lineEx.toFixed(1)} ${lineEy.toFixed(1)}`;
      const arrowPath = `M${ex.toFixed(1)} ${ey.toFixed(1)}L${(bx + nx * ahW).toFixed(1)} ${(by + ny * ahW).toFixed(1)}L${(bx - nx * ahW).toFixed(1)} ${(by - ny * ahW).toFixed(1)}Z`;

      const label = cascadeArcLabel(activeAnn);
      const pillH = 16;
      const pillW = Math.max(30, label.length * 6.4 + 12);
      const apexX = 0.25 * sx + 0.5 * qx + 0.25 * ex;
      const apexY = 0.25 * sy + 0.5 * qy + 0.25 * ey;
      const pillX = Math.min(Math.max(apexX, M.left + pillW / 2 + 2), M.left + w - pillW / 2 - 2);
      const pillY = Math.min(Math.max(apexY, M.top + 8), base - 14);
      const parentAnn = explanation.byPeak.get(pIdx);

      cascade = {
        parentPeak: pIdx,
        parentColor: parentAnn ? annotationColor(parentAnn) : 'var(--ink-2)',
        xP,
        yP,
        xC,
        dirX,
        nudgeParentLabel: qy < yP - 4,
        sx,
        sy,
        arcPath,
        arrowPath,
        label,
        tone: cascadeArcTone(activeAnn),
        pillX,
        pillY,
        pillW,
        pillH,
        pillBox: {
          x0: pillX - pillW / 2 - 4,
          x1: pillX + pillW / 2 + 4,
          y0: pillY - pillH / 2 - 4,
          y1: pillY + pillH / 2 + 4,
        },
        arrowBox: {
          x0: ex - 10,
          x1: ex + 10,
          y0: ey - 10,
          y1: ey + 10,
        },
      };
    }
  }

  const isSpotlightDim = Boolean(explainMode && activePeak !== null);
  const resetView = () => {
    setZoom(null);
    setShowFullRange(false);
  };

  /** Category-filter & spotlight opacity helper for explained stick paths. */
  const stickFilterState = (cat: PeakCategory | null): StickFilterState => {
    if (activeCategory !== null) {
      if (cat !== activeCategory) return { dimClass: true };
      if (isSpotlightDim) return { dimClass: false, opacity: 0.35 };
      if (cat === 'isotope') return { dimClass: false, opacity: 1 };
      return NO_FILTER;
    }
    return NO_FILTER;
  };

  const bubbleAvoidSide: 'left' | 'right' | undefined =
    cascade && hover?.side === 'top' && activePeak === hover.i
      ? cascade.xP <= cascade.xC
        ? 'left'
        : 'right'
      : undefined;

  const step = (d: number) => {
    const s = active ?? sides[0];
    const k = hover ? s.visible.indexOf(hover.i) + d : d > 0 ? 0 : s.visible.length - 1;
    if (s.visible[k] !== undefined) setHoverSynced({ side: s.key, i: s.visible[k] });
  };

  return (
    <figure className="plot">
      <div
        ref={ref}
        className="plot-area"
        style={{ height }}
        tabIndex={0}
        role="group"
        aria-label={
          explainMode && explanation
            ? `Spectrum with ${top.peaks.mz.length} peaks, ${explanation.explainedPeaks} explained. Use arrow keys to read peaks and Enter to pin.`
            : `Spectrum with ${top.peaks.mz.length} peaks. Use the arrow keys to read single peaks.`
        }
        onKeyDown={(e) => {
          if ((e.target as Element).closest('button')) return;
          if (e.key === 'ArrowRight' || e.key === 'ArrowLeft') {
            e.preventDefault();
            step(e.key === 'ArrowRight' ? 1 : -1);
          } else if ((e.key === 'Enter' || e.key === ' ') && explainMode && explanation && onSelectPeak && hover?.side === 'top') {
            if (explanation.byPeak.has(hover.i)) {
              e.preventDefault();
              onSelectPeak(focusedPeak === hover.i ? null : hover.i);
            }
          } else if (e.key === 'Escape' && explainMode && focusedPeak !== null && onSelectPeak) {
            e.preventDefault();
            e.stopPropagation();
            onSelectPeak(null);
          }
        }}
        onBlur={() => setHoverSynced(null)}
        onPointerDown={(e) => {
          if (e.button !== 0 || (e.target as Element).closest('button')) return;
          if (e.pointerType !== 'mouse') {
            const hit = pick(...at(e));
            setHoverSynced(hit);
            if (explainMode && explanation && onSelectPeak) {
              if (hit && explanation.byPeak.has(hit.i)) onSelectPeak(focusedPeak === hit.i ? null : hit.i);
              else if (!hit && focusedPeak !== null) onSelectPeak(null);
            }
            return;
          }
          start.current = clamp(at(e)[0]);
          e.currentTarget.setPointerCapture(e.pointerId);
        }}
        onPointerMove={(e) => {
          const [x, y] = at(e);
          if (start.current !== null && Math.abs(x - start.current) > 4) {
            setHoverSynced(null);
            setDrag([start.current, clamp(x)]);
          } else setHoverSynced(pick(x, y));
        }}
        onPointerUp={(e) => {
          if (drag) {
            const [a, b] = drag.map(toMz).sort((p, q) => p - q);
            if (b - a > 0.05) setZoom([a, b]);
          } else if (start.current !== null && explainMode && explanation && onSelectPeak) {
            const hit = pick(...at(e));
            if (hit && explanation.byPeak.has(hit.i)) onSelectPeak(focusedPeak === hit.i ? null : hit.i);
            else if (!hit && focusedPeak !== null) onSelectPeak(null);
          }
          start.current = null;
          setDrag(null);
        }}
        // the value of a tapped peak stays when the finger is lifted, but not when it only scrolls
        onPointerLeave={(e) => e.pointerType !== 'touch' && setHoverSynced(null)}
        onPointerCancel={() => setHoverSynced(null)}
        onDoubleClick={resetView}
      >
        {width > 0 && (
          <svg width={width} height={height} aria-hidden="true">
            {sides.map((s) =>
              [0.5, 1].map((v) => (
                <line key={`${s.key}${v}`} className="grid" x1={M.left} x2={M.left + w} y1={base + s.dir * v * reach} y2={base + s.dir * v * reach} />
              )),
            )}
            {sides.map((s) => (
              <text key={s.key} className="tick" x={M.left - 8} y={base + s.dir * reach + 4} textAnchor="end">100%</text>
            ))}
            {axis.values.map((v) => (
              <text key={v} className="tick" x={px(v)} y={height - 8} textAnchor="middle">{v.toFixed(axis.digits)}</text>
            ))}
            {parent !== null && (
              <>
                <line className="precursor" x1={parent} x2={parent} y1={M.top - 4} y2={M.top + h} />
                {/* the title of the spectrum stands on the left; keep clear of top-right pill */}
                {parent > M.left + 170 && !(showPrecPill && showFullRange && parent > M.left + w - 135) && (
                  <text className="tick" x={Math.min(parent, M.left + w - 26)} y={11} textAnchor="middle">Precursor</text>
                )}
              </>
            )}
            {sides.map((s) => {
              const offState = s.isExplainedTop ? stickFilterState(null) : NO_FILTER;
              const structState = s.isExplainedTop ? stickFilterState('structure') : NO_FILTER;
              const formulaState = s.isExplainedTop ? stickFilterState('formula') : NO_FILTER;
              const productState = s.isExplainedTop ? stickFilterState('product') : NO_FILTER;
              const mutedState = s.isExplainedTop ? stickFilterState('isotope') : NO_FILTER;
              return (
                <g key={s.key}>
                  <g className={cx('sticks-group', s.isExplainedTop && !activeCategory && isSpotlightDim && 'is-dimmed')}>
                    <path
                      className={cx('stick', 'is-off', offState.dimClass && 'frag-stick-dim')}
                      style={offState.opacity !== undefined ? { opacity: offState.opacity } : undefined}
                      d={s.paths.off}
                    />
                    {s.isExplainedTop ? (
                      <>
                        {s.paths.muted && (
                          <path
                            className={cx('stick', 'is-muted', mutedState.dimClass && 'frag-stick-dim')}
                            style={mutedState.opacity !== undefined ? { opacity: mutedState.opacity } : undefined}
                            d={s.paths.muted}
                          />
                        )}
                        {s.paths.formula && (
                          <path
                            className={cx('stick', 'is-formula', formulaState.dimClass && 'frag-stick-dim')}
                            style={formulaState.opacity !== undefined ? { opacity: formulaState.opacity } : undefined}
                            d={s.paths.formula}
                          />
                        )}
                        {s.paths.structure && (
                          <path
                            className={cx('stick', 'is-explained', structState.dimClass && 'frag-stick-dim')}
                            style={structState.opacity !== undefined ? { opacity: structState.opacity } : undefined}
                            d={s.paths.structure}
                          />
                        )}
                        {s.paths.product && (
                          <path
                            className={cx('stick', 'is-product', productState.dimClass && 'frag-stick-dim')}
                            style={productState.opacity !== undefined ? { opacity: productState.opacity } : undefined}
                            d={s.paths.product}
                          />
                        )}
                        {s.colored.map((d, slot) =>
                          d ? (
                            <path
                              key={slot}
                              className={cx('stick', 'is-colored', structState.dimClass && 'frag-stick-dim')}
                              style={{
                                stroke: FRAGMENT_COLORS[slot],
                                ...(structState.opacity !== undefined ? { opacity: structState.opacity } : {}),
                              }}
                              d={d}
                            />
                          ) : null,
                        )}
                      </>
                    ) : (
                      <path className="stick" d={s.paths.on} />
                    )}
                  </g>
                  <g className="sticks-labels">
                    {s.labels.map((lbl) => {
                      const isCascadeParent = Boolean(s.isExplainedTop && cascade && lbl.i === cascade.parentPeak);
                      const isCascadeTarget = Boolean(s.isExplainedTop && cascade && lbl.i === activePeak);
                      const isSpotlightLabel =
                        s.isExplainedTop &&
                        (lbl.i === activePeak || lbl.i === focusedPeak || lbl.i === cascade?.parentPeak);
                      const lblAnn = s.isExplainedTop && explanation ? explanation.byPeak.get(lbl.i) : undefined;
                      const lblCat = lblAnn ? categoryOf(lblAnn) : null;

                      // Keep cascade arc, pill, arrowhead, and parent launch 100% free of label collisions
                      let labelXPos = lbl.x;
                      let labelAnchor: 'start' | 'middle' | 'end' = 'middle';
                      let hideStem = false;
                      if (isCascadeParent && cascade && cascade.nudgeParentLabel) {
                        const tw = lbl.textW ?? 44;
                        if (cascade.dirX > 0 && cascade.xP - 5 - tw >= M.left) {
                          labelXPos = cascade.xP - 5;
                          labelAnchor = 'end';
                          hideStem = true;
                        } else if (cascade.dirX < 0 && cascade.xP + 5 + tw <= M.left + w) {
                          labelXPos = cascade.xP + 5;
                          labelAnchor = 'start';
                          hideStem = true;
                        }
                      }

                      const overlapsCascade = Boolean(
                        s.isExplainedTop &&
                          cascade &&
                          !isCascadeParent &&
                          lbl.box &&
                          (boxesOverlap(lbl.box, cascade.pillBox) || boxesOverlap(lbl.box, cascade.arrowBox)),
                      );
                      const hideForCascade = isCascadeTarget || overlapsCascade;
                      const lblDimByCat = Boolean(
                        !hideForCascade &&
                          s.isExplainedTop &&
                          activeCategory !== null &&
                          !isSpotlightLabel &&
                          lblCat !== activeCategory,
                      );
                      const lblDimBySpot = Boolean(
                        !hideForCascade && s.isExplainedTop && isSpotlightDim && !isSpotlightLabel && !lblDimByCat,
                      );
                      return (
                        <g key={lbl.i}>
                          {!hideStem &&
                            !hideForCascade &&
                            lbl.stemX !== undefined &&
                            lbl.stemY0 !== undefined &&
                            lbl.stemY1 !== undefined && (
                              <line
                                x1={lbl.stemX}
                                y1={lbl.stemY0}
                                x2={lbl.x}
                                y2={lbl.stemY1}
                                stroke="var(--faint)"
                                strokeWidth="1"
                                opacity={lblDimByCat ? 0.16 : lblDimBySpot ? 0.25 : 0.65}
                              />
                            )}
                          <text
                            className={cx('peak-label', lbl.formula && 'is-formula', lblDimByCat && 'frag-stick-dim')}
                            style={hideForCascade ? { opacity: 0 } : lblDimBySpot ? { opacity: 0.35 } : undefined}
                            x={labelXPos}
                            y={lbl.y ?? s.y(lbl.i) + (s.dir < 0 ? (lbl.formula ? -6 : -5) : 13)}
                            textAnchor={labelAnchor}
                          >
                            {lbl.formula ? svgFormula(lbl.formula, lbl.charge ?? chargeSign) : s.side.peaks.mz[lbl.i].toFixed(4)}
                          </text>
                        </g>
                      );
                    })}
                  </g>
                </g>
              );
            })}
            <line className="axis" x1={M.left} x2={M.left + w} y1={base} y2={base} />
            {cascade &&
              cascade.parentPeak !== focusedPeak &&
              !(hover?.side === 'top' && hover.i === cascade.parentPeak) && (
                <g className="active-peak is-tinted" style={{ color: cascade.parentColor }}>
                  <line x1={cascade.xP} x2={cascade.xP} y1={base} y2={cascade.yP} />
                  <circle cx={cascade.xP} cy={cascade.yP} r="3.2" />
                </g>
              )}
            {pinnedInfo && (
              <g className="pinned-peak" style={{ color: pinnedInfo.color }}>
                <line x1={pinnedInfo.x} x2={pinnedInfo.x} y1={base} y2={pinnedInfo.y} />
                <circle cx={pinnedInfo.x} cy={pinnedInfo.y} r="3.8" />
              </g>
            )}
            {tip && active && (
              <g
                className={cx('active-peak', activePeakColor && 'is-tinted')}
                style={activePeakColor ? { color: activePeakColor } : undefined}
              >
                <line x1={tip.x} x2={tip.x} y1={base} y2={tip.y} />
                <circle cx={tip.x} cy={tip.y} r="3.8" />
              </g>
            )}
            {cascade && (
              <g className={cx('frag-arc', cascade.tone !== 'default' && `is-${cascade.tone}`)}>
                <path d={cascade.arcPath} />
                <circle cx={cascade.sx} cy={cascade.sy} r="2.1" fill="currentColor" />
                <path d={cascade.arrowPath} fill="currentColor" />
                {cascade.label && (
                  <>
                    <rect
                      className="frag-arc-bg"
                      x={cascade.pillX - cascade.pillW / 2}
                      y={cascade.pillY - cascade.pillH / 2}
                      width={cascade.pillW}
                      height={cascade.pillH}
                      rx={cascade.pillH / 2}
                    />
                    <text
                      className="frag-arc-label"
                      x={cascade.pillX}
                      y={cascade.pillY + 3.4}
                      textAnchor="middle"
                    >
                      {cascade.label}
                    </text>
                  </>
                )}
              </g>
            )}
            {drag && <rect className="selection" x={Math.min(...drag)} width={Math.abs(drag[1] - drag[0])} y={M.top} height={h} />}
          </svg>
        )}
        {top.label && <span className="plot-title" style={{ position: 'absolute', left: M.left, top: 0 }}>{top.label}</span>}
        {showPrecPill && (
          <button
            type="button"
            className="plot-prec-pill"
            aria-label={
              showFullRange
                ? 'Fit x-axis to fragment peaks'
                : `Show full m/z range including precursor at ${precursor.toFixed(2)}`
            }
            onClick={() => setShowFullRange((v) => !v)}
            onDoubleClick={(e) => e.stopPropagation()}
          >
            {showFullRange ? '← Fit fragments' : `Precursor ${precursor.toFixed(2)} →`}
          </button>
        )}
        {zoom && <IconButton className="plot-reset" label="Reset zoom" icon="reset" size={16} onClick={resetView} />}
        {tip && active && hover && (
          explainMode ? (
            <FragBubble
              anchor={ref.current}
              x={tip.x}
              y={tip.y}
              hasStructure={hasMiniStructure(hoveredAnn, structure, resolvedDb)}
              avoidSide={bubbleAvoidSide}
            >
              {hoveredAnn ? (
                <FragBubbleBody
                  ann={hoveredAnn}
                  obsMz={active.side.peaks.mz[hover.i]}
                  relPct={(100 * active.side.peaks.int[hover.i]) / active.max}
                  precursor={precursor}
                  polarity={polarity}
                  adduct={adduct}
                  db={resolvedDb}
                  structure={structure}
                  structureTitle={structureTitle}
                  isPinned={Boolean(focusedPeak !== null && hover.side === 'top' && focusedPeak === hover.i)}
                />
              ) : (
                <>
                  <div className="frag-head">
                    <strong className="num">m/z {active.side.peaks.mz[hover.i].toFixed(4)}</strong>
                    <span className="frag-rel num">{fixed((100 * active.side.peaks.int[hover.i]) / active.max, 1)}%</span>
                  </div>
                  <div className="frag-unexplained">Unexplained peak</div>
                </>
              )}
            </FragBubble>
          ) : (
            <Bubble x={tip.x} y={tip.y} width={width} below={active.dir > 0}>
              <strong>{active.side.peaks.mz[hover.i].toFixed(4)}</strong>
              <span>{fixed((100 * active.side.peaks.int[hover.i]) / active.max, 1)}%</span>
              {bottom && <span>{status(active.side, active.side.peaks.mz[hover.i])}</span>}
            </Bubble>
          )
        )}
      </div>
      {bottom && (
        <figcaption style={{ paddingLeft: M.left }}>
          <span className="plot-title">{bottom.label}</span>
          <span className="legend">
            <span><i className="key-line" /> Matched</span>
            <span><i className="key-line is-off" /> Not matched</span>
          </span>
        </figcaption>
      )}
    </figure>
  );
}

function FragBubbleBody({
  ann,
  obsMz,
  relPct,
  precursor,
  polarity,
  adduct,
  db,
  structure,
  structureTitle,
  isPinned = false,
}: {
  ann: FragmentAnnotation;
  obsMz: number;
  relPct: number;
  precursor: number;
  polarity: Pol;
  adduct?: string;
  db: Db | null;
  structure: number;
  structureTitle: string;
  isPinned?: boolean;
}) {
  const color = annotationColor(ann);
  const charge = ionChargeSign(ann, polarity);
  const showParent = ann.kind === 'structure' && ann.atoms.length > 0 && structure >= 0 && db !== null;
  const showProduct = !showParent && hasProductStructure(ann, db);
  const isPrecursor =
    ann.mech === 'precursor' ||
    (ann.kind !== 'isotope' &&
      ann.kind !== 'artifact' &&
      ann.mech !== 'n2_adduct' &&
      !ann.nlFormula &&
      !ann.adductLoss &&
      Math.abs(obsMz - precursor) <= 0.5);
  const badge = mechanismBadge(ann, structure);
  const hasTheo = Number.isFinite(ann.theoMz) && ann.theoMz > 0;

  return (
    <>
      {showParent && db && (
        <div className="frag-mini">
          <Structure
            db={db}
            index={structure}
            title={structureTitle}
            highlights={[{ atoms: ann.atoms, color, opacity: 0.42 }]}
            tight
            decorative
          />
        </div>
      )}
      {showProduct && db && (
        <div className="frag-mini is-product">
          <ProductStructure
            db={db}
            index={ann.productIndex}
            title={ann.productLabel || ann.formula}
            decorative
          />
        </div>
      )}
      <div className="frag-head">
        <span className="frag-id">
          <i className="frag-dot" style={{ background: color }} aria-hidden="true" />
          <strong className="frag-formula">
            <Formula>{ann.formula}</Formula>
            <sup>{charge}</sup>
          </strong>
          {isPinned && <span className="frag-pinned-tag">Pinned</span>}
        </span>
        <span className="frag-rel num">{fixed(relPct, 1)}%</span>
      </div>
      {ann.productLabel && <div className="frag-prod-name">{ann.productLabel}</div>}
      <dl className="frag-metrics num">
        <div>
          <dt>m/z</dt>
          <dd>{obsMz.toFixed(4)}</dd>
        </div>
        <div>
          <dt>Theor.</dt>
          <dd>{hasTheo ? ann.theoMz.toFixed(4) : '–'}</dd>
        </div>
        <div>
          <dt>Δppm</dt>
          <dd>{hasTheo ? signed(ann.ppm, 1) : '–'}</dd>
        </div>
      </dl>
      {ann.adductLoss && ann.nlFormula ? (
        <div className="frag-nl num">
          <span className="frag-nl-label">Loss</span>
          <span>
            −{formatAdductLoss(ann.adductLoss)} − <Formula>{ann.nlFormula}</Formula>
            {ann.nlDa > 0 && (
              <>
                {' '}
                <span className="frag-nl-da">(−{ann.nlDa.toFixed(4)} Da)</span>
              </>
            )}
          </span>
        </div>
      ) : ann.adductLoss ? (
        <div className="frag-nl num">
          <span className="frag-nl-label">Loss</span>
          <span>
            −{formatAdductLoss(ann.adductLoss)}
            {ann.nlDa > 0 && (
              <>
                {' '}
                <span className="frag-nl-da">(−{ann.nlDa.toFixed(4)} Da)</span>
              </>
            )}
          </span>
        </div>
      ) : ann.nlFormula ? (
        <div className="frag-nl num">
          <span className="frag-nl-label">Loss</span>
          <span>
            <span className="frag-nowrap">−{ann.nlDa.toFixed(4)} Da</span> · <Formula>{ann.nlFormula}</Formula>
          </span>
        </div>
      ) : isPrecursor ? (
        <div className="frag-nl">
          <span className="frag-nl-label">Precursor</span>
          <span>{adduct || (polarity === 1 ? '[M−H]−' : '[M+H]+')}</span>
        </div>
      ) : null}
      {ann.cascadeLabel && (
        <div className="frag-cascade num">
          <span className="frag-nl-label">Origin</span>
          <span>{ann.cascadeLabel}</span>
        </div>
      )}
      {ann.alternatives > 0 && (
        <div className="frag-alt">
          {ann.symmetryOnly
            ? `1 of ${ann.alternatives + 1} symmetric sites`
            : `Also fits ${ann.alternatives} other ${ann.alternatives === 1 ? 'place' : 'places'}`}
        </div>
      )}
      {badge && (
        <div className={cx('frag-mech-badge', badge.tone !== 'default' && `is-${badge.tone}`)}>
          {badge.label}
        </div>
      )}
    </>
  );
}

/** Viewport-safe floating popover for fragment explanation peak hover cards. */
function FragBubble({
  anchor,
  x,
  y,
  hasStructure,
  avoidSide,
  children,
}: {
  anchor: HTMLDivElement | null;
  x: number;
  y: number;
  hasStructure: boolean;
  avoidSide?: 'left' | 'right';
  children: ReactNode;
}) {
  const cardRef = useRef<HTMLDivElement>(null);

  useLayoutEffect(() => {
    const place = () => {
      const el = cardRef.current;
      if (!el || !anchor) return;
      const rect = anchor.getBoundingClientRect();
      const dialog = anchor.closest('dialog');
      const bounds = dialog ? dialog.getBoundingClientRect() : null;
      const vw = window.innerWidth;
      const vh = window.innerHeight;
      const margin = 8;
      const gap = 14;
      const minX = Math.max(margin, bounds ? bounds.left + margin : margin);
      const maxX = Math.min(vw - margin, bounds ? bounds.right - margin : vw - margin);
      const ax = rect.left + x;
      const ay = rect.top + y;
      const cw = el.offsetWidth;
      const ch = el.offsetHeight;

      // Place cleanly beside the peak stem: avoid active cascade arc side if room permits, else right in left ~55%.
      const plotW = Math.max(1, rect.width - M.left - M.right);
      const preferRight = avoidSide ? avoidSide === 'left' : (x - M.left) / plotW <= 0.55;
      const rightX = ax + gap;
      const leftX = ax - gap - cw;
      const rightFits = rightX + cw <= maxX;
      const leftFits = leftX >= minX;

      let left: number;
      let placedBeside = true;
      if (preferRight) {
        if (rightFits) left = rightX;
        else if (leftFits) left = leftX;
        else {
          left = Math.min(Math.max(minX, ax - cw / 2), Math.max(minX, maxX - cw));
          placedBeside = false;
        }
      } else {
        if (leftFits) left = leftX;
        else if (rightFits) left = rightX;
        else {
          left = Math.min(Math.max(minX, ax - cw / 2), Math.max(minX, maxX - cw));
          placedBeside = false;
        }
      }
      left = Math.min(Math.max(margin, left), Math.max(margin, vw - cw - margin));

      // Anchor vertically beside the stem below any peak label above the tip,
      // clamped below the plot's top edge (never overlapping the KPI strip above)
      // and strictly inside the viewport (8px margin on all sides).
      const minPlotTop = Math.max(margin, rect.top + M.top);
      const maxViewportTop = Math.max(margin, vh - ch - margin);
      const desiredTop = placedBeside
        ? Math.min(ay + 2, rect.bottom - 64)
        : Math.min(ay + gap, rect.bottom - 64);
      const top = Math.max(margin, Math.min(Math.max(minPlotTop, desiredTop), maxViewportTop));

      el.style.left = `${Math.round(left)}px`;
      el.style.top = `${Math.round(top)}px`;
    };
    place();
    window.addEventListener('scroll', place, { capture: true, passive: true });
    window.addEventListener('resize', place, { passive: true });
    return () => {
      window.removeEventListener('scroll', place, true);
      window.removeEventListener('resize', place);
    };
  }, [anchor, x, y, hasStructure, avoidSide, children]);

  if (!anchor) return null;
  return createPortal(
    <div ref={cardRef} className={cx('bubble', 'frag-bubble', hasStructure && 'has-structure')}>
      {children}
    </div>,
    anchor.closest('dialog') ?? document.body,
  );
}

/** Small box next to a data point. */
export function Bubble({ x, y, width, below, children }: { x: number; y: number; width: number; below?: boolean; children: ReactNode }) {
  const right = x > width - 170;
  return (
    <div
      className={cx('bubble', right && 'is-left')}
      style={{ left: x, top: y, transform: `translate(${right ? 'calc(-100% - 12px)' : '12px'}, ${below ? '0' : '-50%'})` }}
    >
      {children}
    </div>
  );
}
