import { useMemo, useRef, useState, type PointerEvent, type ReactNode } from 'react';
import type { Peaks } from '../engine/types';
import type { Compared } from '../lib/features';
import { fixed } from '../lib/format';
import { ticks } from '../lib/scale';
import { cx, IconButton, useWidth } from './ui';

export interface Side {
  peaks: Peaks;
  label?: string;
  compared?: Compared;
}

interface Hover {
  side: 'top' | 'bottom';
  i: number;
}

// two rows above the plot (titles, peak labels), one or two below (peak labels, axis)
const M = { left: 40, right: 12, top: 20, bottom: 24 };
const LABEL = 16;

/** The precursor and low fragments are not compared. */
const status = (s: Side, mz: number) =>
  s.compared?.matched.has(mz) ? 'Matched' : s.compared?.used.has(mz) ? 'Not matched' : 'Not compared';

/** Fragment spectrum; with `bottom` a mirror plot. Drag to zoom, double-click to reset. */
export function SpectrumPlot({ top, bottom, precursor, height = bottom ? 320 : 240 }: {
  top: Side;
  bottom?: Side;
  precursor: number;
  height?: number;
}) {
  const [ref, width] = useWidth<HTMLDivElement>();
  const [zoom, setZoom] = useState<[number, number] | null>(null);
  const [drag, setDrag] = useState<[number, number] | null>(null);
  const [hover, setHover] = useState<Hover | null>(null);
  const start = useRef<number | null>(null);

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
  const labelX = (mz: number) => Math.min(Math.max(px(mz), M.left + 24), M.left + w - 24);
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
    const paths = { on: '', off: '' };
    for (const i of visible) {
      const on = !bottom || s.side.compared?.matched.has(mz[i]);
      paths[on ? 'on' : 'off'] += `M${px(mz[i]).toFixed(1)} ${base}V${y(i).toFixed(1)}`;
    }
    // label the strongest peaks that have room: no other label close by, no higher peak behind the text
    const labels: number[] = [];
    for (const i of [...visible].sort((a, b) => int[b] - int[a])) {
      if (labels.length >= (width < 480 ? 4 : 8) || int[i] < 0.04 * max) break;
      const x = labelX(mz[i]);
      if (
        labels.every((k) => Math.abs(labelX(mz[k]) - x) > 58) &&
        visible.every((k) => Math.abs(px(mz[k]) - x) > 25 || ((int[k] - int[i]) / max) * reach < 4)
      ) labels.push(i);
    }
    return { ...s, max: max || 1, y, visible, paths, labels };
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

  const step = (d: number) => {
    const s = active ?? sides[0];
    const k = hover ? s.visible.indexOf(hover.i) + d : d > 0 ? 0 : s.visible.length - 1;
    if (s.visible[k] !== undefined) setHover({ side: s.key, i: s.visible[k] });
  };

  return (
    <figure className="plot">
      <div
        ref={ref}
        className="plot-area"
        style={{ height }}
        tabIndex={0}
        role="group"
        aria-label={`Spectrum with ${top.peaks.mz.length} peaks. Use the arrow keys to read single peaks.`}
        onKeyDown={(e) => {
          if (e.key === 'ArrowRight' || e.key === 'ArrowLeft') {
            e.preventDefault();
            step(e.key === 'ArrowRight' ? 1 : -1);
          }
        }}
        onBlur={() => setHover(null)}
        onPointerDown={(e) => {
          if (e.button !== 0 || (e.target as Element).closest('button')) return;
          if (e.pointerType !== 'mouse') {
            setHover(pick(...at(e)));
            return;
          }
          start.current = clamp(at(e)[0]);
          e.currentTarget.setPointerCapture(e.pointerId);
        }}
        onPointerMove={(e) => {
          const [x, y] = at(e);
          if (start.current !== null && Math.abs(x - start.current) > 4) {
            setHover(null);
            setDrag([start.current, clamp(x)]);
          } else setHover(pick(x, y));
        }}
        onPointerUp={() => {
          if (drag) {
            const [a, b] = drag.map(toMz).sort((p, q) => p - q);
            if (b - a > 0.05) setZoom([a, b]);
          }
          start.current = null;
          setDrag(null);
        }}
        // the value of a tapped peak stays when the finger is lifted, but not when it only scrolls
        onPointerLeave={(e) => e.pointerType !== 'touch' && setHover(null)}
        onPointerCancel={() => setHover(null)}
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
              <g key={s.key}>
                <path className="stick is-off" d={s.paths.off} />
                <path className="stick" d={s.paths.on} />
                {s.labels.map((i) => (
                  <text
                    key={i}
                    className="peak-label"
                    x={labelX(s.side.peaks.mz[i])}
                    y={s.y(i) + (s.dir < 0 ? -5 : 13)}
                    textAnchor="middle"
                  >
                    {s.side.peaks.mz[i].toFixed(4)}
                  </text>
                ))}
              </g>
            ))}
            <line className="axis" x1={M.left} x2={M.left + w} y1={base} y2={base} />
            {tip && active && (
              <g className="active-peak">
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
          <Bubble x={tip.x} y={tip.y} width={width} below={active.dir > 0}>
            <strong>{active.side.peaks.mz[hover.i].toFixed(4)}</strong>
            <span>{fixed((100 * active.side.peaks.int[hover.i]) / active.max, 1)}%</span>
            {bottom && <span>{status(active.side, active.side.peaks.mz[hover.i])}</span>}
          </Bubble>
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
