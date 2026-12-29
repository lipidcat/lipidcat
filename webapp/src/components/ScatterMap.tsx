import { useEffect, useMemo, useRef, useState, type PointerEvent, type ReactNode } from 'react';
import { ticks } from '../lib/scale';
import { useDark } from '../lib/theme';
import { Bubble } from './SpectrumPlot';
import { IconButton, useWidth } from './ui';

export interface Box {
  x: [number, number];
  y: [number, number];
}

interface Props {
  x: ArrayLike<number>;
  y: ArrayLike<number>;
  /** series of each point */
  group: ArrayLike<number>;
  /** CSS colour variable per series */
  colors: string[];
  /** series drawn first (and small) to last (on top) */
  order: number[];
  /** series drawn as open circles */
  hollow?: number;
  /** full axis range */
  domain: Box;
  zoom: Box | null;
  onZoom: (box: Box | null) => void;
  onPick: (i: number) => void;
  /** false = a click on this point does nothing */
  canPick?: (i: number) => boolean;
  describe: (i: number) => ReactNode;
  label: string;
}

const M = { left: 48, right: 12, top: 28, bottom: 38 };

/** RT against m/z on a canvas. Hover for details, click to open, drag to zoom. */
export function ScatterMap({ x, y, group, colors, order, hollow, domain, zoom, onZoom, onPick, canPick = () => true, describe, label }: Props) {
  const [ref, width] = useWidth<HTMLDivElement>();
  const height = width < 600 ? 250 : 312;
  const canvas = useRef<HTMLCanvasElement>(null);
  const dark = useDark();
  const [hover, setHover] = useState(-1);
  const [drag, setDrag] = useState<[number, number, number, number] | null>(null);
  const start = useRef<[number, number] | null>(null);
  /** where the mouse or finger went down: only a press that begins and ends here opens an entry */
  const press = useRef<[number, number] | null>(null);

  const view = zoom ?? domain;
  const w = Math.max(10, width - M.left - M.right);
  const h = height - M.top - M.bottom;

  const pos = useMemo(() => {
    const px = new Float32Array(x.length);
    const py = new Float32Array(x.length);
    for (let i = 0; i < x.length; i++) {
      const inside = x[i] >= view.x[0] && x[i] <= view.x[1] && y[i] >= view.y[0] && y[i] <= view.y[1];
      px[i] = inside ? M.left + ((x[i] - view.x[0]) / (view.x[1] - view.x[0])) * w : NaN;
      py[i] = inside ? M.top + h - ((y[i] - view.y[0]) / (view.y[1] - view.y[0])) * h : NaN;
    }
    return { px, py };
  }, [x, y, view, w, h]);

  const xt = ticks(view.x[0], view.x[1], Math.max(3, Math.floor(w / 110)));
  const yt = ticks(view.y[0], view.y[1], 4);

  useEffect(() => {
    const c = canvas.current;
    if (!c || !width) return;
    const ratio = window.devicePixelRatio || 1;
    c.width = Math.round(width * ratio);
    c.height = Math.round(height * ratio);
    const g = c.getContext('2d')!;
    g.scale(ratio, ratio);
    const css = getComputedStyle(document.documentElement);
    const color = (v: string) => css.getPropertyValue(v).trim();

    g.strokeStyle = color('--c-grid');
    g.lineWidth = 1;
    g.beginPath();
    for (const v of yt.values) {
      const yy = Math.round(M.top + h - ((v - view.y[0]) / (view.y[1] - view.y[0])) * h) + 0.5;
      g.moveTo(M.left, yy);
      g.lineTo(M.left + w, yy);
    }
    g.stroke();

    const few = pos.px.length < 600;
    order.forEach((s, rank) => {
      const small = rank === 0 && !few;
      const open = s === hollow;
      const r = small ? 1.7 : open ? 3.5 : 4;
      g.fillStyle = color(open ? '--panel' : colors[s]);
      g.globalAlpha = small ? 0.75 : 1;
      g.strokeStyle = color(open ? colors[s] : '--panel');
      g.lineWidth = open ? 1.8 : 1;
      for (let i = 0; i < pos.px.length; i++) {
        if (group[i] !== s || Number.isNaN(pos.px[i])) continue;
        g.beginPath();
        g.arc(pos.px[i], pos.py[i], r, 0, 7);
        g.fill();
        if (!small) g.stroke();
      }
    });
    // `dark` is listed because the colours come from CSS
  }, [pos, group, colors, order, hollow, width, height, view, w, h, dark]); // eslint-disable-line react-hooks/exhaustive-deps

  // the hovered row may be gone after filtering
  const active = hover >= 0 && hover < x.length && !Number.isNaN(pos.px[hover]) ? hover : -1;

  const at = (e: PointerEvent): [number, number] => {
    const r = ref.current!.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  };

  const nearest = (cx: number, cy: number) => {
    let best = -1;
    let dist = 18 * 18;
    for (let i = 0; i < pos.px.length; i++) {
      const d = (pos.px[i] - cx) ** 2 + (pos.py[i] - cy) ** 2;
      // named series win over the pale background points nearby
      const bias = group[i] === order[0] ? d + 9 : d;
      if (bias < dist) {
        dist = bias;
        best = i;
      }
    }
    return best;
  };

  const release = () => {
    press.current = null;
    start.current = null;
    setDrag(null);
  };

  const clampX = (v: number) => Math.min(Math.max(v, M.left), M.left + w);
  const clampY = (v: number) => Math.min(Math.max(v, M.top), M.top + h);

  return (
    <div
      ref={ref}
      className="map"
      style={{ height, cursor: active >= 0 && canPick(active) ? 'pointer' : 'crosshair' }}
      role="img"
      aria-label={label}
      onPointerDown={(e) => {
        if (e.button !== 0 || (e.target as Element).closest('button')) return;
        const p = at(e);
        press.current = p;
        if (e.pointerType === 'mouse') {
          start.current = [clampX(p[0]), clampY(p[1])];
          e.currentTarget.setPointerCapture(e.pointerId);
        }
      }}
      onPointerMove={(e) => {
        const [cx, cy] = at(e);
        const s = start.current;
        if (s && Math.hypot(cx - s[0], cy - s[1]) > 5) {
          setHover(-1);
          setDrag([s[0], s[1], clampX(cx), clampY(cy)]);
        } else if (e.pointerType === 'mouse') setHover(nearest(cx, cy));
      }}
      onPointerUp={(e) => {
        const [cx, cy] = at(e);
        if (drag) {
          const [ax, bx] = [drag[0], drag[2]].sort((a, b) => a - b);
          const [ay, by] = [drag[1], drag[3]].sort((a, b) => a - b);
          if (bx - ax > 8 && by - ay > 8) {
            const ux = (p: number) => view.x[0] + ((p - M.left) / w) * (view.x[1] - view.x[0]);
            const uy = (p: number) => view.y[0] + ((M.top + h - p) / h) * (view.y[1] - view.y[0]);
            onZoom({ x: [ux(ax), ux(bx)], y: [uy(by), uy(ay)] });
          }
        } else if (press.current && Math.hypot(cx - press.current[0], cy - press.current[1]) < 10) {
          const i = nearest(cx, cy);
          if (i >= 0 && canPick(i)) onPick(i);
        }
        release();
      }}
      onPointerCancel={release}
      onPointerLeave={() => setHover(-1)}
      onDoubleClick={() => onZoom(null)}
    >
      <canvas ref={canvas} style={{ width, height }} />
      {width > 0 && (
        <svg width={width} height={height} aria-hidden="true">
          {xt.values.map((v) => (
            <text key={v} className="tick" x={M.left + ((v - view.x[0]) / (view.x[1] - view.x[0])) * w} y={M.top + h + 16} textAnchor="middle">{v.toFixed(xt.digits)}</text>
          ))}
          {yt.values.map((v) => (
            <text key={v} className="tick" x={M.left - 8} y={M.top + h - ((v - view.y[0]) / (view.y[1] - view.y[0])) * h + 4} textAnchor="end">{v.toFixed(yt.digits)}</text>
          ))}
          <text className="axis-title" x={M.left + w} y={height - 4} textAnchor="end">RT (min)</text>
          <text className="axis-title" x={M.left - 8} y={11} textAnchor="end">m/z</text>
          <line className="axis" x1={M.left} x2={M.left + w} y1={M.top + h} y2={M.top + h} />
          {active >= 0 && <circle className="ring" cx={pos.px[active]} cy={pos.py[active]} r="6.5" />}
          {drag && (
            <rect className="selection" x={Math.min(drag[0], drag[2])} y={Math.min(drag[1], drag[3])} width={Math.abs(drag[2] - drag[0])} height={Math.abs(drag[3] - drag[1])} />
          )}
        </svg>
      )}
      {zoom && <IconButton className="plot-reset" label="Reset zoom" icon="reset" size={16} onClick={() => onZoom(null)} />}
      {active >= 0 && !drag && (
        <Bubble x={pos.px[active]} y={pos.py[active]} width={width} below={pos.py[active] < 50}>
          {describe(active)}
        </Bubble>
      )}
    </div>
  );
}
