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

export function annotationColor(ann: FragmentAnnotation): string {
  if (ann.kind === 'structure') return fragmentColor(ann.color) ?? 'var(--accent)';
  if (ann.kind === 'product') return 'var(--frag-product)';
  if (ann.kind === 'isotope' || ann.kind === 'artifact') return 'var(--muted)';
  return 'var(--accent)';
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

/** Approximate rendered SVG text width (px) of a charged formula label at 11px font-weight 500. */
function estimateFormulaTextWidth(formula: string, chargeLen = 1): number {
  let w = chargeLen > 1 ? 8.5 : 5.5; // superscript charge sign (or radical •+/•−)
  for (let i = 0; i < formula.length; i++) {
    const c = formula.charCodeAt(i);
    if (c >= 48 && c <= 57) w += 4.7; // subscript digit (0.74em)
    else if (c >= 97 && c <= 122) w += 4.6; // lowercase element letter (e.g. Si, Cl, Na)
    else w += 7.3; // uppercase element letter
  }
  return Math.max(24, w);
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
  onHoverPeak?: (peakIdx: number | null) => void;
  onSelectPeak?: (peakIdx: number | null) => void;
}) {
  const { db: ctxDb } = useDbState();
  const resolvedDb = db ?? ctxDb;
  const [ref, width] = useWidth<HTMLDivElement>();
  const [zoom, setZoom] = useState<[number, number] | null>(null);
  const [drag, setDrag] = useState<[number, number] | null>(null);
  const [hover, setHover] = useState<Hover | null>(null);
  const start = useRef<number | null>(null);
  const lastHover = useRef<number | null>(null);
  const onHoverRef = useRef(onHoverPeak);
  onHoverRef.current = onHoverPeak;

  const explainMode = Boolean(explanation && !bottom);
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

  const [x0, x1] = zoom ?? full;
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
    const paths = { on: '', off: '', explained: '', product: '', muted: '' };
    const colored: string[] = isExplainedTop ? new Array<string>(FRAGMENT_COLORS.length).fill('') : [];
    const productCaps: { i: number; x: number; y: number }[] = [];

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
          else paths.explained += seg;
        } else if (ann.kind === 'product') {
          paths.product += seg;
          if (base - yPos >= 8) productCaps.push({ i, x: xPos, y: yPos });
        } else if (ann.kind === 'isotope' || ann.kind === 'artifact') {
          paths.muted += seg;
        } else {
          paths.explained += seg;
        }
      }
    } else {
      for (const i of visible) {
        const on = !bottom || s.side.compared?.matched.has(mz[i]);
        paths[on ? 'on' : 'off'] += `M${px(mz[i]).toFixed(1)} ${base}V${y(i).toFixed(1)}`;
      }
    }

    // label the strongest peaks that have room: no other label close by, no higher peak behind the text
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
      const minLabelY = M.top + 8; // clears plot-title (0..16) and Precursor tick (y=11)
      const rowGap = 16.5; // > 16.2px rendered formula bbox height
      const padX = 8; // 4px breathing room on each side
      const maxLift = 14.5; // gentle 2-level vertical stagger
      const placed: { i: number; x: number; y: number; halfW: number; textHalfW: number; formula: string; charge: string }[] = [];

      const stemClear = (cx: number, ly: number, textHalfW: number, skipIdx: number) =>
        visible.every((k) => k === skipIdx || Math.abs(px(mz[k]) - cx) > textHalfW + 2 || y(k) > ly + 2.5);
      const labelsClear = (cx: number, ly: number, halfW: number, ignoreIdx = -1) =>
        placed.every((p, idx) => idx === ignoreIdx || Math.abs(p.x - cx) >= p.halfW + halfW || Math.abs(p.y - ly) >= rowGap);

      for (const i of candidates) {
        if (placed.length >= maxLabels || int[i] < 0.03 * max) break;
        const ann = explanation.byPeak.get(i)!;
        const formula = ann.formula;
        const charge = ionChargeSign(ann, polarity);
        const textW = estimateFormulaTextWidth(formula, charge.length);
        const textHalfW = textW / 2;
        const halfW = (textW + padX) / 2;
        const px0 = px(mz[i]);
        const baseY = y(i) - 6;
        const maxNudge = Math.min(12, textHalfW * 0.4);
        const dxOpts = [0];
        if (maxNudge >= 5) dxOpts.push(-6, 6);
        if (maxNudge >= 10) dxOpts.push(-maxNudge, maxNudge);

        let inserted = false;
        for (const dy of [0, -3.5, -12]) {
          const ly = baseY + dy;
          if (ly < minLabelY) continue;
          for (const dx of dxOpts) {
            const cx = clampLabelX(px0 + dx, halfW);
            if (labelsClear(cx, ly, halfW) && stemClear(cx, ly, textHalfW, i)) {
              placed.push({ i, x: cx, y: ly, halfW, textHalfW, formula, charge });
              inserted = true;
              break;
            }
          }
          if (inserted) break;
        }
        if (inserted) continue;

        // 2-level gentle vertical stagger: lift a single blocking higher label so close tall peaks both fit
        for (const dy of [0, -3.5]) {
          const ly = baseY + dy;
          if (ly < minLabelY) continue;
          for (const dx of dxOpts) {
            const cx = clampLabelX(px0 + dx, halfW);
            if (!stemClear(cx, ly, textHalfW, i)) continue;
            let blockerIdx = -1;
            let blockerCount = 0;
            for (let idx = 0; idx < placed.length; idx++) {
              const p = placed[idx];
              if (Math.abs(p.x - cx) < p.halfW + halfW && Math.abs(p.y - ly) < rowGap) {
                blockerIdx = idx;
                blockerCount++;
                if (blockerCount > 1) break;
              }
            }
            if (blockerCount === 1) {
              const bp = placed[blockerIdx];
              const targetBy = ly - rowGap;
              const lift = y(bp.i) - 6 - targetBy;
              if (lift > 0 && lift <= maxLift && targetBy >= minLabelY) {
                if (labelsClear(bp.x, targetBy, bp.halfW, blockerIdx) && stemClear(bp.x, targetBy, bp.textHalfW, bp.i)) {
                  bp.y = targetBy;
                  placed.push({ i, x: cx, y: ly, halfW, textHalfW, formula, charge });
                  inserted = true;
                  break;
                }
              }
            }
          }
          if (inserted) break;
        }
      }

      for (const p of placed) labels.push({ i: p.i, x: p.x, y: p.y, formula: p.formula, charge: p.charge });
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

    return { ...s, max: max || 1, y, visible, paths, colored, productCaps, labels, isExplainedTop };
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

  const isDimmed = Boolean(explainMode && focusedPeak !== null && !hover);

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
        onDoubleClick={() => setZoom(null)}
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
                {/* the title of the spectrum stands on the left */}
                {parent > M.left + 170 && (
                  <text className="tick" x={Math.min(parent, M.left + w - 26)} y={11} textAnchor="middle">Precursor</text>
                )}
              </>
            )}
            {sides.map((s) => (
              <g key={s.key} className={cx('sticks-group', s.isExplainedTop && isDimmed && 'is-dimmed')}>
                <path className="stick is-off" d={s.paths.off} />
                {s.isExplainedTop ? (
                  <>
                    {s.paths.muted && <path className="stick is-muted" d={s.paths.muted} />}
                    {s.paths.explained && <path className="stick is-explained" d={s.paths.explained} />}
                    {s.paths.product && <path className="stick is-product" d={s.paths.product} />}
                    {s.productCaps.map((cap) => (
                      <circle key={cap.i} className="stick-product-cap" cx={cap.x} cy={cap.y} r="2.2" />
                    ))}
                    {s.colored.map((d, slot) =>
                      d ? <path key={slot} className="stick is-colored" style={{ stroke: FRAGMENT_COLORS[slot] }} d={d} /> : null,
                    )}
                  </>
                ) : (
                  <path className="stick" d={s.paths.on} />
                )}
                {s.labels.map((lbl) => (
                  <text
                    key={lbl.i}
                    className={cx('peak-label', lbl.formula && 'is-formula')}
                    x={lbl.x}
                    y={lbl.y ?? s.y(lbl.i) + (s.dir < 0 ? (lbl.formula ? -6 : -5) : 13)}
                    textAnchor="middle"
                  >
                    {lbl.formula ? svgFormula(lbl.formula, lbl.charge ?? chargeSign) : s.side.peaks.mz[lbl.i].toFixed(4)}
                  </text>
                ))}
              </g>
            ))}
            <line className="axis" x1={M.left} x2={M.left + w} y1={base} y2={base} />
            {pinnedInfo && (
              <g className="pinned-peak" style={{ color: pinnedInfo.color }}>
                <line x1={pinnedInfo.x} x2={pinnedInfo.x} y1={base} y2={pinnedInfo.y} />
                <circle cx={pinnedInfo.x} cy={pinnedInfo.y} r="4" />
              </g>
            )}
            {tip && active && (
              <g
                className={cx('active-peak', activePeakColor && 'is-tinted')}
                style={activePeakColor ? { color: activePeakColor } : undefined}
              >
                <line x1={tip.x} x2={tip.x} y1={base} y2={tip.y} />
                <circle cx={tip.x} cy={tip.y} r="4" />
              </g>
            )}
            {drag && <rect className="selection" x={Math.min(...drag)} width={Math.abs(drag[1] - drag[0])} y={M.top} height={h} />}
          </svg>
        )}
        {top.label && <span className="plot-title" style={{ position: 'absolute', left: M.left, top: 0 }}>{top.label}</span>}
        {zoom && <IconButton className="plot-reset" label="Reset zoom" icon="reset" size={16} onClick={() => setZoom(null)} />}
        {tip && active && hover && (
          explainMode ? (
            <FragBubble
              anchor={ref.current}
              x={tip.x}
              y={tip.y}
              hasStructure={hasMiniStructure(hoveredAnn, structure, resolvedDb)}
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
          <span className="frag-prod-label">
            {ann.productLabel ? `Proposed product · ${ann.productLabel}` : 'Proposed product'}
          </span>
        </div>
      )}
      <div className="frag-head">
        <span className="frag-id">
          <i className="frag-dot" style={{ background: color }} aria-hidden="true" />
          <strong className="frag-formula">
            <Formula>{ann.formula}</Formula>
            <sup>{charge}</sup>
          </strong>
        </span>
        <span className="frag-rel num">{fixed(relPct, 1)}%</span>
      </div>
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
  children,
}: {
  anchor: HTMLDivElement | null;
  x: number;
  y: number;
  hasStructure: boolean;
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

      // Place cleanly beside the peak stem: right in the left ~55% of the plot, flipping left in the right ~45%.
      const plotW = Math.max(1, rect.width - M.left - M.right);
      const preferRight = (x - M.left) / plotW <= 0.55;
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
  }, [anchor, x, y, hasStructure, children]);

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
