import { useMemo } from 'react';
import type { Db } from '../engine/types';
import { cx } from './ui';

export interface StructureHighlight {
  atoms: readonly number[];
  color: string;
  opacity?: number;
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
  className,
  decorative,
}: {
  db: Db;
  index: number;
  title: string;
  highlights?: readonly StructureHighlight[];
  className?: string;
  decorative?: boolean;
}) {
  const { size, lines, shapes, atoms: allAtoms, bonds: allBonds } = db.structures;
  const coords = allAtoms?.[index];
  const bonds = allBonds?.[index];
  const metrics = useMemo(() => highlightMetrics(coords, bonds), [coords, bonds]);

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
      viewBox={`0 0 ${size[0]} ${size[1]}`}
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
      <path d={lines[index]} fill="none" stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round" />
      <path d={shapes[index]} fill="currentColor" />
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
  if (!products || index < 0 || index >= products.lines.length) return null;
  const { size, lines, shapes } = products;
  const linePath = lines[index];
  const shapePath = shapes[index];

  return (
    <svg
      className={cx('structure', className)}
      viewBox={`0 0 ${size[0]} ${size[1]}`}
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
