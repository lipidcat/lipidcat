import { useEffect, useLayoutEffect, useMemo, useRef, useState, type PointerEvent, type ReactNode } from 'react';
import { createPortal } from 'react-dom';
import type { Db, FragmentAnnotation, Peaks, Pol, SpectrumExplanation } from '../engine/types';
import { useDbState } from '../lib/db';
import type { Compared } from '../lib/features';
import { fixed, formulaParts, signed } from '../lib/format';
import { ticks } from '../lib/scale';
import { Formula } from './FeatureParts';
import { Structure } from './Structure';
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
  formula?: string;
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
  /** centre of a peak label, kept inside the plot */
  const labelX = (mz: number, halfW = 24) => Math.min(Math.max(px(mz), M.left + halfW), M.left + w - halfW);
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
    const paths = { on: '', off: '', explained: '' };
    const colored: string[] = isExplainedTop ? new Array<string>(FRAGMENT_COLORS.length).fill('') : [];

    if (isExplainedTop && explanation) {
      for (const i of visible) {
        const seg = `M${px(mz[i]).toFixed(1)} ${base}V${y(i).toFixed(1)}`;
        const ann = explanation.byPeak.get(i);
        if (!ann) paths.off += seg;
        else if (ann.color >= 0 && ann.color < FRAGMENT_COLORS.length) colored[ann.color] += seg;
        else paths.explained += seg;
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
      const candidates = visible
        .filter((i) => explanation.byPeak.has(i))
        .sort((a, b) => {
          const diff = int[b] - int[a];
          if (diff !== 0) return diff;
          return (explanation.byPeak.get(b)!.color >= 0 ? 1 : 0) - (explanation.byPeak.get(a)!.color >= 0 ? 1 : 0);
        });
      const widths = new Map<number, number>();
      const estWidth = (i: number) => {
        let ew = widths.get(i);
        if (ew === undefined) {
          const f = explanation.byPeak.get(i)!.formula;
          ew = Math.max(38, f.length * 6.0 + 12);
          widths.set(i, ew);
        }
        return ew;
      };
      for (const i of candidates) {
        if (labels.length >= maxLabels || int[i] < 0.03 * max) break;
        const ew = estWidth(i);
        const halfW = ew / 2;
        const x = labelX(mz[i], halfW);
        const yi = y(i);
        if (
          labels.every((k) => Math.abs(k.x - x) > (estWidth(k.i) + ew) / 2 + 5 || Math.abs(y(k.i) - yi) > 16) &&
          visible.every((k) => Math.abs(px(mz[k]) - x) > halfW + 2 || ((int[k] - int[i]) / (max || 1)) * reach < 4)
        ) {
          labels.push({ i, x, formula: explanation.byPeak.get(i)!.formula });
        }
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
  const activePeakColor = hoveredAnn ? (fragmentColor(hoveredAnn.color) ?? 'var(--accent)') : null;

  let pinnedInfo: { x: number; y: number; color: string } | null = null;
  if (explainMode && explanation && focusedPeak !== null && focusedPeak >= 0 && focusedPeak < topSide.side.peaks.mz.length) {
    const mz = topSide.side.peaks.mz[focusedPeak];
    if (mz >= x0 && mz <= x1) {
      const ann = explanation.byPeak.get(focusedPeak);
      pinnedInfo = {
        x: px(mz),
        y: topSide.y(focusedPeak),
        color: ann ? (fragmentColor(ann.color) ?? 'var(--accent)') : 'var(--ink)',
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
                    {s.paths.explained && <path className="stick is-explained" d={s.paths.explained} />}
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
                    y={s.y(lbl.i) + (s.dir < 0 ? (lbl.formula ? -6 : -5) : 13)}
                    textAnchor="middle"
                  >
                    {lbl.formula ? svgFormula(lbl.formula, chargeSign) : s.side.peaks.mz[lbl.i].toFixed(4)}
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
              hasStructure={Boolean(hoveredAnn && hoveredAnn.kind === 'structure' && hoveredAnn.atoms.length > 0 && structure >= 0 && resolvedDb)}
            >
              {hoveredAnn ? (
                <FragBubbleBody
                  ann={hoveredAnn}
                  obsMz={active.side.peaks.mz[hover.i]}
                  relPct={(100 * active.side.peaks.int[hover.i]) / active.max}
                  precursor={precursor}
                  chargeSign={chargeSign}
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
  chargeSign,
  adduct,
  db,
  structure,
  structureTitle,
}: {
  ann: FragmentAnnotation;
  obsMz: number;
  relPct: number;
  precursor: number;
  chargeSign: string;
  adduct?: string;
  db: Db | null;
  structure: number;
  structureTitle: string;
}) {
  const color = fragmentColor(ann.color) ?? 'var(--accent)';
  const showStructure = ann.kind === 'structure' && ann.atoms.length > 0 && structure >= 0 && db !== null;
  const isPrecursor = !ann.nlFormula && Math.abs(obsMz - precursor) <= 1.5;
  const isRearrangement = structure >= 0 && ann.kind === 'formula';

  return (
    <>
      {showStructure && db && (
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
      <div className="frag-head">
        <span className="frag-id">
          <i className="frag-dot" style={{ background: color }} aria-hidden="true" />
          <strong className="frag-formula">
            <Formula>{ann.formula}</Formula>
            <sup>{chargeSign}</sup>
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
          <dd>{ann.theoMz.toFixed(4)}</dd>
        </div>
        <div>
          <dt>Δppm</dt>
          <dd>{signed(ann.ppm, 1)}</dd>
        </div>
      </dl>
      {ann.nlFormula ? (
        <div className="frag-nl num">
          <span className="frag-nl-label">Loss</span>
          <span>
            −{ann.nlDa.toFixed(4)} Da · <Formula>{ann.nlFormula}</Formula>
          </span>
        </div>
      ) : isPrecursor ? (
        <div className="frag-nl">
          <span className="frag-nl-label">Precursor</span>
          <span>{adduct || (chargeSign === '−' ? '[M−H]−' : '[M+H]+')}</span>
        </div>
      ) : null}
      {ann.alternatives > 0 && (
        <div className="frag-alt">
          Also fits {ann.alternatives} other {ann.alternatives === 1 ? 'place' : 'places'}
        </div>
      )}
      {isRearrangement && <div className="frag-tag">Formula match (rearrangement)</div>}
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
      const minX = Math.max(8, bounds ? bounds.left + 8 : 8);
      const maxX = Math.min(vw - 8, bounds ? bounds.right - 8 : vw - 8);
      const ax = rect.left + x;
      const ay = rect.top + y;
      const cw = el.offsetWidth;
      const ch = el.offsetHeight;
      const gap = 14;

      let left: number;
      let top: number;
      if (ax + gap + cw <= maxX) {
        left = ax + gap;
        top = Math.min(Math.max(8, ay - ch * 0.45), Math.max(8, vh - ch - 8));
      } else if (ax - gap - cw >= minX) {
        left = ax - gap - cw;
        top = Math.min(Math.max(8, ay - ch * 0.45), Math.max(8, vh - ch - 8));
      } else {
        left = Math.min(Math.max(8, ax - cw / 2), Math.max(8, vw - cw - 8));
        const above = ay - ch - gap;
        top = above >= 8 ? above : Math.min(ay + gap, Math.max(8, vh - ch - 8));
      }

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
