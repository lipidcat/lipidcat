import { useMemo } from 'react';
import type { Db } from '../engine/types';
import { cx } from './ui';

export interface StructureHighlight {
  atoms: readonly number[];
  color: string;
  opacity?: number;
}

const PATH_TOKEN_RE = /[A-Za-z]|[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?/g;
const MIN_VIEWBOX_SPAN = 72;
const DEFAULT_CANVAS: [number, number] = [360, 200];

/** Compute a tightly cropped SVG viewBox ("x y w h") from RDKit path data with zero clipping. */
export function tightViewBox(
  lines: string,
  shapes: string,
  fallback: [number, number],
  pad = 12,
): string {
  let minX = Infinity;
  let minY = Infinity;
  let maxX = -Infinity;
  let maxY = -Infinity;

  const include = (x: number, y: number) => {
    if (!Number.isFinite(x) || !Number.isFinite(y)) return;
    if (x < minX) minX = x;
    if (x > maxX) maxX = x;
    if (y < minY) minY = y;
    if (y > maxY) maxY = y;
  };

  for (const d of [lines, shapes]) {
    if (!d) continue;
    const tokens = d.match(PATH_TOKEN_RE);
    if (!tokens) continue;
    let i = 0;
    let cmd = '';
    let cx = 0;
    let cy = 0;
    let sx = 0;
    let sy = 0;

    while (i < tokens.length) {
      const tok = tokens[i];
      if (tok.length === 1 && ((tok >= 'A' && tok <= 'Z') || (tok >= 'a' && tok <= 'z'))) {
        cmd = tok;
        i++;
        if (cmd === 'Z' || cmd === 'z') {
          cx = sx;
          cy = sy;
        }
        continue;
      }
      switch (cmd) {
        case 'M':
        case 'L':
        case 'T': {
          if (i + 1 >= tokens.length) {
            i = tokens.length;
            break;
          }
          cx = Number(tokens[i]);
          cy = Number(tokens[i + 1]);
          i += 2;
          include(cx, cy);
          if (cmd === 'M') {
            sx = cx;
            sy = cy;
            cmd = 'L';
          }
          break;
        }
        case 'm':
        case 'l':
        case 't': {
          if (i + 1 >= tokens.length) {
            i = tokens.length;
            break;
          }
          cx += Number(tokens[i]);
          cy += Number(tokens[i + 1]);
          i += 2;
          include(cx, cy);
          if (cmd === 'm') {
            sx = cx;
            sy = cy;
            cmd = 'l';
          }
          break;
        }
        case 'H': {
          cx = Number(tokens[i++]);
          include(cx, cy);
          break;
        }
        case 'h': {
          cx += Number(tokens[i++]);
          include(cx, cy);
          break;
        }
        case 'V': {
          cy = Number(tokens[i++]);
          include(cx, cy);
          break;
        }
        case 'v': {
          cy += Number(tokens[i++]);
          include(cx, cy);
          break;
        }
        case 'Q':
        case 'S': {
          if (i + 3 >= tokens.length) {
            i = tokens.length;
            break;
          }
          include(Number(tokens[i]), Number(tokens[i + 1]));
          cx = Number(tokens[i + 2]);
          cy = Number(tokens[i + 3]);
          i += 4;
          include(cx, cy);
          break;
        }
        case 'q':
        case 's': {
          if (i + 3 >= tokens.length) {
            i = tokens.length;
            break;
          }
          include(cx + Number(tokens[i]), cy + Number(tokens[i + 1]));
          cx += Number(tokens[i + 2]);
          cy += Number(tokens[i + 3]);
          i += 4;
          include(cx, cy);
          break;
        }
        case 'C': {
          if (i + 5 >= tokens.length) {
            i = tokens.length;
            break;
          }
          include(Number(tokens[i]), Number(tokens[i + 1]));
          include(Number(tokens[i + 2]), Number(tokens[i + 3]));
          cx = Number(tokens[i + 4]);
          cy = Number(tokens[i + 5]);
          i += 6;
          include(cx, cy);
          break;
        }
        case 'c': {
          if (i + 5 >= tokens.length) {
            i = tokens.length;
            break;
          }
          include(cx + Number(tokens[i]), cy + Number(tokens[i + 1]));
          include(cx + Number(tokens[i + 2]), cy + Number(tokens[i + 3]));
          cx += Number(tokens[i + 4]);
          cy += Number(tokens[i + 5]);
          i += 6;
          include(cx, cy);
          break;
        }
        case 'A': {
          if (i + 6 >= tokens.length) {
            i = tokens.length;
            break;
          }
          cx = Number(tokens[i + 5]);
          cy = Number(tokens[i + 6]);
          i += 7;
          include(cx, cy);
          break;
        }
        case 'a': {
          if (i + 6 >= tokens.length) {
            i = tokens.length;
            break;
          }
          cx += Number(tokens[i + 5]);
          cy += Number(tokens[i + 6]);
          i += 7;
          include(cx, cy);
          break;
        }
        default: {
          i++;
          break;
        }
      }
    }
  }

  if (!Number.isFinite(minX) || !Number.isFinite(minY)) {
    return `0 0 ${fallback[0]} ${fallback[1]}`;
  }

  const rawW = maxX - minX;
  const rawH = maxY - minY;
  const w = Math.max(MIN_VIEWBOX_SPAN, Math.min(fallback[0], rawW + pad * 2), rawW + 4);
  const h = Math.max(MIN_VIEWBOX_SPAN, Math.min(fallback[1], rawH + pad * 2), rawH + 4);
  const x = (minX + maxX) / 2 - w / 2;
  const y = (minY + maxY) / 2 - h / 2;
  return `${x.toFixed(1)} ${y.toFixed(1)} ${w.toFixed(1)} ${h.toFixed(1)}`;
}

/** Scale highlight atom radius and bond stroke to the molecule's median drawn bond length. */
function highlightMetrics(coords: Float32Array | undefined, bonds: Uint16Array | undefined): { r: number; bondW: number } {
  if (!coords || !bonds || bonds.length < 2) return { r: 7.5, bondW: 6.8 };
  const lengths: number[] = [];
  for (let i = 0; i + 1 < bonds.length; i += 2) {
    const a = bonds[i] * 2;
    const b = bonds[i + 1] * 2;
    if (a + 1 >= coords.length || b + 1 >= coords.length) continue;
    const d = Math.hypot(coords[a] - coords[b], coords[a + 1] - coords[b + 1]);
    if (d > 0) lengths.push(d);
  }
  if (!lengths.length) return { r: 7.5, bondW: 6.8 };
  lengths.sort((u, v) => u - v);
  const med = lengths[Math.floor(lengths.length / 2)];
  return {
    r: Math.min(9.5, Math.max(4.8, med * 0.32)),
    bondW: Math.min(8.6, Math.max(4.4, med * 0.28)),
  };
}

/** 2D structure. Drawn from stored paths, so it follows the text colour. */
export function Structure({
  db,
  index,
  title,
  highlights,
  tight = false,
  className,
  decorative,
}: {
  db: Db;
  index: number;
  title: string;
  highlights?: readonly StructureHighlight[];
  tight?: boolean;
  className?: string;
  decorative?: boolean;
}) {
  const { size, lines, shapes, atoms: allAtoms, bonds: allBonds } = db.structures;
  const linePath = lines[index] ?? '';
  const shapePath = shapes[index] ?? '';
  const coords = allAtoms?.[index];
  const bonds = allBonds?.[index];
  const hasHighlights = Boolean(highlights?.length);
  const metrics = useMemo(() => highlightMetrics(coords, bonds), [coords, bonds]);
  const viewBox = useMemo(
    () => (tight ? tightViewBox(linePath, shapePath, size, hasHighlights ? 14 : 12) : `0 0 ${size[0]} ${size[1]}`),
    [tight, linePath, shapePath, size, hasHighlights],
  );

  const layers = useMemo(() => {
    if (!highlights?.length || !coords || !coords.length) return null;
    const nAtoms = coords.length / 2;
    const out: { color: string; opacity: number; bondPath: string; pts: [number, number, number][] }[] = [];
    for (const h of highlights) {
      if (!h.atoms.length) continue;
      const set = new Set<number>();
      for (const a of h.atoms) {
        if (a >= 0 && a < nAtoms) set.add(a);
      }
      if (!set.size) continue;
      let bondPath = '';
      if (bonds) {
        for (let i = 0; i + 1 < bonds.length; i += 2) {
          const a = bonds[i];
          const b = bonds[i + 1];
          if (set.has(a) && set.has(b)) {
            bondPath += `M${coords[a * 2].toFixed(1)} ${coords[a * 2 + 1].toFixed(1)}L${coords[b * 2].toFixed(1)} ${coords[b * 2 + 1].toFixed(1)}`;
          }
        }
      }
      const pts: [number, number, number][] = [];
      for (const a of set) pts.push([a, coords[a * 2], coords[a * 2 + 1]]);
      out.push({ color: h.color, opacity: h.opacity ?? 0.34, bondPath, pts });
    }
    return out.length ? out : null;
  }, [highlights, coords, bonds]);

  return (
    <svg
      className={cx('structure', className)}
      viewBox={viewBox}
      role={decorative ? undefined : 'img'}
      aria-label={decorative ? undefined : `Structure of ${title}`}
      aria-hidden={decorative || undefined}
    >
      {layers && (
        <g className="structure-highlights" aria-hidden="true">
          {layers.map((layer, i) => (
            <g key={i} className="structure-hl" opacity={layer.opacity}>
              {layer.bondPath && (
                <path
                  d={layer.bondPath}
                  fill="none"
                  stroke={layer.color}
                  strokeWidth={metrics.bondW}
                  strokeLinecap="round"
                  strokeLinejoin="round"
                />
              )}
              {layer.pts.map(([a, x, y]) => (
                <circle key={a} cx={x} cy={y} r={metrics.r} fill={layer.color} />
              ))}
            </g>
          ))}
        </g>
      )}
      <path d={linePath} fill="none" stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round" />
      <path d={shapePath} fill="currentColor" />
    </svg>
  );
}

/** 2D rearrangement product ion structure. Drawn from stored paths, so it follows the text colour. */
export function ProductStructure({
  db,
  index,
  title,
  className,
  decorative,
}: {
  db: Db;
  index: number;
  title: string;
  className?: string;
  decorative?: boolean;
}) {
  const products = db.frag?.products;
  const valid = Boolean(products && index >= 0 && index < products.lines.length);
  const linePath = valid && products ? products.lines[index] : '';
  const shapePath = valid && products ? products.shapes[index] : '';
  const fallback = valid && products ? products.size : DEFAULT_CANVAS;
  const viewBox = useMemo(
    () => (valid ? tightViewBox(linePath, shapePath, fallback, 10) : `0 0 ${fallback[0]} ${fallback[1]}`),
    [valid, linePath, shapePath, fallback],
  );

  if (!valid) return null;

  return (
    <svg
      className={cx('structure', className)}
      viewBox={viewBox}
      role={decorative ? undefined : 'img'}
      aria-label={decorative ? undefined : `Proposed product structure of ${title}`}
      aria-hidden={decorative || undefined}
    >
      {linePath && (
        <path d={linePath} fill="none" stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round" />
      )}
      {shapePath && <path d={shapePath} fill="currentColor" />}
    </svg>
  );
}
